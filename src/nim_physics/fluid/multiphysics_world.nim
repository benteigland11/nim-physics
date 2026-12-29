## Layer 6: Unified 4-Paradigm Multi-Physics Orchestrator (Build Slice 16)
##
## Composes all four 3D physics paradigms in a single lockstep, zero-allocation,
## bitwise-deterministic (`serial == T=1,2,4,8`, `ARC == ORC`) solver:
##   1. Layer 3 Rigid Bodies (`PhysicsWorld[T]`)
##   2. Layer 3 Featherstone Articulations (`Articulation[T]`, zero-alloc RK4 + `K_L` / `K_{b,a}`)
##   3. Layer 5 XPBD Soft Bodies (`SoftBody[T]`, zero-alloc rigid-soft coupling)
##   4. Layer 6 XPBD-PBF Fluids (`PbfFluidSystem[T]`, unified tagged dynamic-boundary SoA)
##
## Additional hydrodynamic & solid-solid features:
##   - Central Monaghan-Cleary boundary viscosity (exact linear & angular momentum conservation)
##   - Opt-in Akinci (2013) cohesion `C(r)` + curvature surface tension & fluid-solid adhesion `A(r)`
##   - Direct Rigid-Articulation 2-way narrowphase contact (`collideShapes` + Featherstone `K_L` + PGS)
##
## References:
## - Macklin, Muller, Chentanez & Kim (2014), ACM TOG 33(4), Article 153
## - Akinci, Ihmsen, Akinci, Solenthaler & Teschner (2012), ACM TOG 31(4), Article 62
## - Akinci, Akinci & Teschner (2013), ACM TOG 32(6), Article 182
## - Cleary (1998), Appl. Math. Modelling 22(12), 981-993; Monaghan (2005), Rep. Prog. Phys. 68(8)
## - Featherstone (2008), Rigid Body Dynamics Algorithms

import std/math
from cg/universal_fluid_coupling3d_nim/src/fluid_coupling3d_lib as cgFc import nil
import ../math/[vec3, mat3, quat, transform, aabb, simd4]
import ../determinism
import ../collision/[shapes, analytic]
import ../dynamics/[arena, spatial, articulation, contact_cache, world]
import ../soft/[soft_body, xpbd, coupling]
import ../parallel/pool
import ./[kernels, boundary, pbf_solver, fluid_coupling, fluid_multiphysics, rheology, view_factors, acoustic_probes, reverb_enclosure, vibro_panel]

const
  MpKindRigid* = 0'u8
  MpKindSoft*  = 1'u8
  MpKindArt*   = 2'u8
  MaxLocalRigid = 16
  MaxLocalSoftV = 32
  MaxLocalArtL  = 16

type
  MultiPhysicsConfig*[T: SomeFloat] = object
    boundaryViscosity*: T       ## Central Monaghan-Cleary fluid-solid viscosity nu_b >= 0 (default 0)
    surfaceTensionGamma*: T     ## Opt-in Akinci (2013) cohesion/curvature gamma >= 0 (default 0)
    useSurfaceCurvature*: bool  ## Include surface-normal curvature term when gamma > 0 (default true)
    adhesionBeta*: T            ## Opt-in Akinci (2013) fluid-solid adhesion beta >= 0 (default 0)
    enableRigidSoftContact*: bool
    enableRigidArtContact*: bool
    rigidArtPgsIters*: int      ## Default 4
    rigidArtBaumgarte*: T       ## Default 0.2
    rigidArtSlop*: T            ## Default 0.001
    enableRigidArtWarmStart*: bool     ## Default true (persistent contact warm-start cache)
    rigidArtWarmStartScale*: T         ## Default 0.95
    rigidArtRestitutionThresh*: T      ## Default 0.25 m/s (bounce guard skips warm-start)
    enableSoftArtContact*: bool        ## Default true (completes 6/6 pairwise couplings)
    softArtPgsIters*: int              ## Default 6
    softArtBaumgarte*: T               ## Default 0.2
    softArtSlop*: T                    ## Default 0.0005
    softArtPosPushFrac*: T             ## Default 0.8 (mass-weighted positional pushback)
    softArtFriction*: T                ## Default 0.5
    softArtRestitution*: T             ## Default 0.1
    useArtRk4*: bool            ## Default true (zero-alloc RK4 for articulations)
    softSubstepsPerFluidSubstep*: int ## Default 1
    useSlabSimd*: bool          ## Default true (ContigSlab + Simd4 unified 4-paradigm Pass A/B)
    slabMaxPerParticle*: int32  ## Default 96
    enableSoftArtWarmStart*: bool        ## Default: true
    softArtWarmStartScale*: T            ## Default: 0.95
    softArtRestitutionThresh*: T         ## Default: 0.25
    softArtMaxBiasRate*: T               ## Default: 24.0 Hz (Hertz-capped Baumgarte; 0 = uncapped)
    softArtUseDtRatio*: bool             ## Default: true (scales warm impulses by clamp(subDt/prevSubDt, 0.25, 2.0))
    enableFluidXsphCohesion*: bool       ## Default: false (opt-in unified Cleary XSPH + Vort + Akinci cohesion)
    enableMonolithicViscosity*: bool     ## Default: false (Slice 20: monolithic SPD fluid+solid viscous PCG)
    monolithicViscMaxIters*: int         ## Default: 80
    monolithicViscTol*: T                ## Default: 1e-5 (f32) / 1e-9 (f64)
    enableDynamicBoundaryGranular*: bool ## Default: false (Slice 20: Macklin granular friction on dynamic solids)
    enableSolidThermalCoupling*: bool    ## Default: false (Slice 20: two-way fluid-solid thermal dT-PCG)
    porousUseJacobi*: bool               ## Default: false (Slice 22: false = GS, true = per-body count-scaled Jacobi)
    enableSolidContactConduction*: bool  ## Default: false (Slice 24: conjugate solid-solid thermal contact conduction)
    solidContactThermal*: ThermalContactModel[T] ## Default: tccNone (Slice 24)
    frictionHeating*: FrictionHeatModel[T]       ## Default: fhpNone (Slice 25: solid-solid frictional heating)
    radAmbientTemp*: T                           ## Default: 300 K (Slice 26: gray-body enclosure ambient temp)
    solidThermalPicardIters*: int                ## Default: 48 (Slice 26: nonlinear Picard iters for radiation/softening)

  DynThermalSample*[T: SomeFloat] = object
    ## Slice 24: optional per-sample heterogeneous dynamic boundary thermal properties.
    active*: bool
    conductivity*: T       ## k_b (W/(m*K)); 0 with robinH <= 0 => adiabatic patch
    robinH*: T             ## Robin heat transfer coefficient h_b (W/(m^2*K))
    imposedFlux*: T        ## Imposed surface flux q''_b (W/m^2)
    localNormal*: Vec3[T]  ## Outward normal in body/link local frame (zero => isotropic area)
    hasNormal*: bool

  SoftRigidThermalContact*[T: SomeFloat] = object
    softIdx*, rigidDense*: int32
    impulse*: T            ## Accumulated normal impulse (N*s) over the soft substeps
    frictionEnergyJ*: T    ## Slice 25: accumulated frictional heat (J)
    sweepSpeedA*, sweepSpeedB*: T ## Tangential sweep speeds (m/s) for soft (A) and rigid (B)
    muEff*: T              ## Slice 26: effective pair friction coefficient for Archard wear

  SolidThermalEdge*[T: SomeFloat] = object
    ## Slice 24/25/26: canonical pair-aggregated solid-solid thermal contact edge.
    kindA*, kindB*: uint8
    ownA*, subA*, ownB*, subB*: int32
    nodeA*, nodeB*: int32  ## thermal DOF index, -1 = isothermal (Dirichlet) solid
    impulse*: T
    forceN*: T
    conductance*: T
    kA*, kB*, tA*, tB*: T
    eA*, eB*: T            ## Effective thermal effusivities (W*sqrt(s)/(m^2*K))
    frictionEnergyJ*: T    ## Net pair frictional dissipation (J)
    sweepSpeedA*, sweepSpeedB*: T ## Energy-weighted tangential sweep speeds (m/s)
    muEff*: T              ## Slice 26: energy-weighted effective friction coefficient

  SolidRadiativeEdge*[T: SomeFloat] = object
    ## Slice 26: symmetrized Gebhart-Oppenheim gray-body radiative exchange edge.
    kindA*, kindB*: uint8
    ownA*, subA*, ownB*, subB*: int32
    wRad*: T               ## Symmetric exchange area W_ij >= 0 (m^2)
    wBand*: array[MaxWsggBands, T]  ## Slice 30: per-band WSGGM exchange areas W_ij^(b)
    nodeA*, nodeB*: int32  ## Resolved thermal DOF index, -1 = isothermal (Dirichlet) solid
    tA*, tB*: T            ## Resolved surface temperatures (K)

  RaWarmEntry*[T: SomeFloat] = object
    artIdx*, linkIdx*, rBindIdx*: int32
    featureId*: uint64
    localOnRigid*, normal*: Vec3[T]
    jn*, jt1*, jt2*: T

  RaContact[T: SomeFloat] = object
    rBindIdx, rDense, artIdx, linkIdx: int32
    featureId: uint64
    localOnRigid, pt, nOnRigid, t1, t2: Vec3[T]
    pen, targetVn, fric: T
    jnAcc, jt1Acc, jt2Acc: T
    frictionEnergyJ, sweepSpeedA, sweepSpeedB: T

  SaWarmEntry*[T: SomeFloat] = object
    key*: uint64        ## Canonical (aIdx<<48)|(lIdx<<36)|(sIdx<<24)|(vIdx&0xFFFFFF)
    normal*: Vec3[T]
    jn*, jt1*, jt2*: T

  SaContact[T: SomeFloat] = object
    softIdx, vertIdx, artIdx, linkIdx: int32
    key: uint64
    pt, nOnSoft, t1, t2: Vec3[T]
    pen, targetVn, fric: T
    jnAcc, jt1Acc, jt2Acc: T
    frictionEnergyJ, sweepSpeedA, sweepSpeedB: T

  MpRigidView[T: SomeFloat] = object
    isDyn: bool
    pos: Vec3[T]
    invMass: T
    invInertiaWorld: Mat3[T]

  MpSoftView[T: SomeFloat] = object
    invMass: ptr UncheckedArray[T]
    triVerts: ptr UncheckedArray[array[3, int32]]
    baryWeights: ptr UncheckedArray[array[3, T]]

  MpArtView[T: SomeFloat] = object
    nLinks: int
    useCrossLinks: bool
    xWorld: ptr UncheckedArray[SpatialTransform[T]]
    kDiag: ptr UncheckedArray[Mat6[T]]
    kFull: ptr UncheckedArray[Mat6[T]]

  ThermoelasticCouplingMode* = enum
    thmDiscreteEnthalpy,       ## Slice 26: discrete enthalpy K + C_V*T + phi(T)*W_0 = const (bit-identical)
    thmHelmholtzThermoelastic  ## Slice 27: unified Helmholtz free energy + Gough-Joule/Kelvin + Mayer comp

  SolidThermalState*[T: SomeFloat] = object
    enabled*: bool
    temp*: T               ## Current solid temperature (K)
    heatCapacity*: T       ## Total heat capacity C_s = m_s * c_p (J/K); <= 0 = isothermal wall
    conductivity*: T       ## Thermal conductivity k_s (W/(m*K))
    heatSourceW*: T        ## Slice 24: internal heat source Q_s (W) for finite-capacity solids (default 0)
    volumetricHeatCapacity*: T ## Slice 25: rho*c_p (J/(m^3*K)); derives effusivity if thermalEffusivity <= 0
    thermalEffusivity*: T      ## Slice 25: e = sqrt(k*rho*c_p) (W*sqrt(s)/(m^2*K))
    radAmbientExchange*: T     ## Slice 26: open-enclosure ambient exchange area w_{a,i} >= 0 (m^2)
    frictionModel*: ThermalFrictionModel[T]   ## Slice 26: temperature-dependent mu(T_int)
    softeningModel*: ThermalSofteningModel[T] ## Slice 26: soft-body thermal softening phi(T)
    wearCoeff*: T              ## Slice 26: dimensionless Archard wear coefficient K >= 0
    hardness0*: T              ## Slice 26: reference indentation hardness H_0 (Pa)
    wearVolume*: T             ## Slice 26: passive cumulative Archard wear volume (m^3)
    expansionModel*: ThermalExpansionModel[T] ## Slice 27: active isotropic thermal expansion F_th(T)
    thermoMode*: ThermoelasticCouplingMode    ## Slice 27: discrete-enthalpy vs unified Helmholtz coupling
    useMayerComp*: bool                       ## Slice 27: Mayer heat-capacity compensation (default true)
    cavErosionDef*: CavitationErosionDef[T]   ## Slice 33: Franc 2-stage cavitation erosion definition
    cavErosion*: CavitationErosionState[T]    ## Slice 33: cumulative cavitation pit damage & eroded volume

  MultiBandPathResult* = object
    nBands*: int
    tauArr*: array[MaxAcousticBands, float64]
    optDepth*: array[MaxAcousticBands, float64]
    ampTrans*: array[MaxAcousticBands, float64]
    zProbe*: array[MaxAcousticBands, float64]

  AcousticBandVoxelCache*[T: SomeFloat] = object
    nx*, ny*, nz*, nBands*: int
    bMin*, bMax*, invDx*: Vec3[T]
    cellActive*: seq[uint8]
    cArrBand*: seq[T]
    alphaBand*: seq[T]
    zBand*: seq[T]

  AcousticEnclosure3D*[T: SomeFloat] = object
    enabled*: bool
    shoebox*: ShoeboxEnclosure[T]
    maxIsmOrder*: int
    enableDiffuseTail*: bool
    useCloudForIsm*: bool
    baffles*: seq[AcousticWallPatch[T]]

  AcousticVoxelGrid*[T: SomeFloat] = object
    nx*, ny*, nz*: int
    bMin*, bMax*, invDx*: Vec3[T]
    alphaV*: seq[T]
    r0Mean*: seq[T]
    weightSum*: seq[T]

  MultiPhysicsCoupler*[T: SomeFloat] = object
    cfg*: MultiPhysicsConfig[T]
    rigidBinds*: seq[FluidRigidBinding[T]]
    softBinds*: seq[SoftFluidBinding[T]]
    artBinds*: seq[ArtFluidBinding[T]]
    # Pre-allocated scratch (zero steady-state allocs)
    rDenseIdx: seq[int32]
    rViews: seq[MpRigidView[T]]
    rVel: seq[Vec3[T]]
    rOmega: seq[Vec3[T]]
    rLinImp: seq[Vec3[T]]
    rAngImp: seq[Vec3[T]]
    rTouched: seq[bool]
    sViews: seq[MpSoftView[T]]
    aViews: seq[MpArtView[T]]
    artKDiag: seq[seq[Mat6[T]]]
    artKFull: seq[seq[Mat6[T]]]
    artDvBuf: seq[seq[SpatialVec[T]]]
    artDdqBuf: seq[seq[T]]
    artLinkImp: seq[seq[SpatialVec[T]]]
    artRk4Scratch: seq[ArtRk4Scratch[T]]
    softRigidScratch: SoftRigidScratch[T]
    # Single tagged dynamic-boundary SoA
    dbPos: seq[Vec3[T]]
    dbPosX*, dbPosY*, dbPosZ*: seq[T]
    dbVel: seq[Vec3[T]]
    dbPsi: seq[T]
    dbKind: seq[uint8]
    dbOwnerIdx: seq[int32]
    dbSubIdx: seq[int32]
    dynGrid: FluidHashGrid[T]
    dynGridInit: bool
    dbSlab*: FluidSlabNeighbors
    # Cached local bounding radii for zero-alloc All-Paradigm CFL (Design A+)
    rMaxLocalRad: seq[T]
    artLinkMaxRad: seq[seq[T]]
    lastSubsteps*: int
    # Fluid surface-tension & hydro scratch
    surfNormals: seq[Vec3[T]]
    hydroDv: seq[Vec3[T]]
    # Rigid-Art & Soft-Art contact scratch + persistent warm-start cache (zero-alloc)
    raContacts: seq[RaContact[T]]
    raWarmPrev*, raWarmCurr*: seq[RaWarmEntry[T]]
    raWarmHits*: int
    saContacts: seq[SaContact[T]]
    saWarmPrev*, saWarmCurr*: seq[SaWarmEntry[T]]
    saPrevSubDt*: T
    saWarmHits*: int
    softAabbs: seq[Aabb[T]]
    artKFresh: seq[bool]
    # Slice 20: Monolithic SPD fluid-solid viscous PCG scratch (zero steady-state allocs)
    lastMonolithicViscIters*: int
    # Slice 33: monotonic simulation clock & far-field monopole acoustic probes (zero steady-state allocs)
    simTime*: float64
    acousticProbes*: seq[AcousticProbe3D[T]]
    acousticGrid*: AcousticVoxelGrid[T]
    acousticBandBank*: AcousticBandBank[T]
    acousticBandWeights*: array[MaxAcousticBands, float64]
    acousticBandCache*: AcousticBandVoxelCache[T]
    acousticEnclosure*: AcousticEnclosure3D[T]
    probeReverbTanks*: seq[DiffuseReverbTank]
    # Slice 38: fluid-loaded elastic wall panels & their acoustic centres (default empty)
    elasticWalls*: seq[ElasticWallPanel[T]]
    elasticWallCenters*: seq[Vec3[T]]
    rPcgX, rPcgB, rPcgR, rPcgZ, rPcgP, rPcgAp: seq[SpatialVec[T]]
    rChol6: seq[Cholesky6[T]]
    rA6Buf: seq[SpatialInertia[T]]
    rInertiaWorld: seq[Mat3[T]]
    rMass: seq[T]
    sPcgX, sPcgB, sPcgR, sPcgZ, sPcgP, sPcgAp: seq[seq[Vec3[T]]]
    sDiagInv: seq[seq[SymMat3[T]]]
    aPcgX, aPcgB, aPcgR, aPcgZ, aPcgP, aPcgAp: seq[seq[T]]
    aDLinkSp, aIcBuf: seq[seq[SpatialInertia[T]]]
    aVBuf, aFBuf: seq[seq[SpatialVec[T]]]
    aCrbaA, aCholL, aCholY, aDiagInv: seq[seq[T]]
    aUseChol: seq[bool]
    # Slice 20: Dynamic-boundary granular friction scratch
    granDbCount: seq[int32]
    granDbDp: seq[Vec3[T]]
    # Slice 20: Two-way fluid-solid thermal coupling state & scratch
    lastCoupledThermalIters*: int
    rigidThermal*: seq[SolidThermalState[T]]
    softThermal*: seq[SolidThermalState[T]]
    artLinkThermal*: seq[seq[SolidThermalState[T]]]
    thermSolidB, thermSolidDiag, thermSolidDt, thermSolidR, thermSolidZ, thermSolidP, thermSolidAp: seq[T]
    thermSolidTStar, thermSolidT0, thermSolidC: seq[T]
    thermSolidKind: seq[uint8]
    thermSolidOwn, thermSolidSub: seq[int32]
    thermRigidNodeIdx, thermSoftNodeIdx: seq[int32]
    thermArtNodeIdx: seq[seq[int32]]
    # Slice 22: Two-way porous rigid Darcy-Forchheimer drag
    porousRigid*: seq[DarcyPorousDef[T]]
    porousCount: seq[int32]
    porousTouchStamp: seq[int32]
    # Slice 23: Two-way porous SoftBody & Articulation Darcy-Forchheimer drag
    porousSoft*: seq[DarcyPorousDef[T]]
    porousArt*: seq[DarcyPorousDef[T]]
    porousSoftBestB: seq[int32]
    porousSoftBestR2: seq[T]
    porousSoftVertCount: seq[seq[int32]]
    porousSoftVertImp: seq[seq[Vec3[T]]]
    porousArtBestB: seq[int32]
    porousArtBestR2: seq[T]
    porousArtCount: seq[int32]
    porousArtLinkImp: seq[seq[SpatialVec[T]]]
    # Slice 24: heterogeneous dynamic thermal boundary samples, solid-solid contact edges & soft-rigid contacts
    hasDynHetThermal*: bool
    rigidDynTherm: seq[seq[DynThermalSample[T]]]
    softDynTherm: seq[seq[DynThermalSample[T]]]
    artDynTherm: seq[seq[seq[DynThermalSample[T]]]]
    dbCond, dbRobinH, dbFlux: seq[T]
    dbNormal: seq[Vec3[T]]
    dbHet: seq[bool]
    dbSampleIdx: seq[int32]
    srContacts: seq[SoftRigidThermalContact[T]]
    solidThermalEdges*: seq[SolidThermalEdge[T]]
    denseToRigidBind: seq[int32]
    lastSubDt*: T
    # Slice 26: Gray-body radiative enclosure edges & soft-body discrete enthalpy scratch
    solidRadiativeEdges*: seq[SolidRadiativeEdge[T]]
    softRefStrainEnergy*: seq[T]
    thermSolidSoftW0: seq[T]
    thermSolidPhi0: seq[T]
    thermSolidBaseDiag: seq[T]
    thermRadEdgeDtG: seq[T]
    # Slice 27: Thermoelastic SNH O(1) summaries & dynamic radiative enclosure aggregation scratch
    softStrainPrev*: seq[SnhStrainSummary]
    softStrainCurr*: seq[SnhStrainSummary]
    softStrainPrevValid*: seq[bool]
    softMu0*: seq[float64]
    softLam0*: seq[float64]
    thermSolidHelmholtz: seq[bool]
    thermSolidPrevUel: seq[float64]
    thermSolidPrevUcomp: seq[float64]
    thermSolidMechWork: seq[float64]
    lastAppliedRadRefresh: int
    # Slice 28: participating-media fluid-zone radiative coupling (per fluid particle)
    fluidRadActive*: bool
    fluidRadZoneOf*: seq[int32]       ## zone index per fluid particle (-1 = unzoned)
    fluidRadOmega*: seq[T]           ## volume weight omega_p = V_p / sum_{q in zone} V_q
    fluidRadWallW*: seq[T]           ## nf x nNodes: solid-node -> particle exchange area (SG distributed)
    fluidRadDirW*: seq[T]            ## nf: isothermal (Dirichlet) solid -> particle exchange area
    fluidRadDirT4*: seq[T]           ## nf: sum_s W_sp * T_s^4 over isothermal solids
    fluidRadGG*: seq[T]              ## m x m wall-reflected gas-gas exchange areas
    fluidRadAmbW*: seq[T]            ## nf: particle -> ambient exchange area (GA distributed + fluid ambient)
    fluidRadZones*: int
    fluidRadSolidAmb*: seq[T]        ## participating SA accumulated per solid node key (diagnostic)
    pmP1NbrReady: bool
    fluidRadPatchSG*: seq[T]         ## nPatch x m SG snapshot from last participating refresh
    fluidRadPatchGA*: seq[T]         ## m GA^refl snapshot
    fluidRadPatchKind*: seq[uint8]
    fluidRadPatchOwn*, fluidRadPatchSub*: seq[int32]
    fluidRadPatches*: int
    # Slice 30: WSGGM non-gray multi-band radiative buffers & telemetry
    radWsgg*: WsggModel[T]
    fluidRadWallBandW*: seq[T]     ## (nf * nNodes) * MaxWsggBands
    fluidRadGGBand*: seq[T]        ## nB * mz * mz
    fluidRadAmbBandW*: seq[T]      ## nf * MaxWsggBands
    solidRadAmbBandW*: seq[T]      ## nNodes * MaxWsggBands
    fluidRadPatchSGBand*: seq[T]   ## nB * nPatch * mz
    fluidRadPatchGABand*: seq[T]   ## nB * mz
    solidRadPatchAmbBand*: seq[T]  ## nB * nPatch
    lastPicardNonMonoHits*: int
  
proc defaultMultiPhysicsConfig*[T: SomeFloat](): MultiPhysicsConfig[T] =
  MultiPhysicsConfig[T](
    boundaryViscosity: T(0),
    surfaceTensionGamma: T(0),
    useSurfaceCurvature: true,
    adhesionBeta: T(0),
    enableRigidSoftContact: true,
    enableRigidArtContact: true,
    rigidArtPgsIters: 4,
    rigidArtBaumgarte: T(0.2),
    rigidArtSlop: T(0.001),
    enableRigidArtWarmStart: true,
    rigidArtWarmStartScale: T(0.95),
    rigidArtRestitutionThresh: T(0.25),
    enableSoftArtContact: true,
    softArtPgsIters: 6,
    softArtBaumgarte: T(0.2),
    softArtSlop: T(0.0005),
    softArtPosPushFrac: T(0.8),
    softArtFriction: T(0.5),
    softArtRestitution: T(0.1),
    useArtRk4: true,
    softSubstepsPerFluidSubstep: 1,
    useSlabSimd: true,
    slabMaxPerParticle: 96'i32,
    enableSoftArtWarmStart: true,
    softArtWarmStartScale: T(0.95),
    softArtRestitutionThresh: T(0.25),
    softArtMaxBiasRate: T(24.0),
    softArtUseDtRatio: true,
    enableFluidXsphCohesion: false,
    enableMonolithicViscosity: false,
    monolithicViscMaxIters: 80,
    monolithicViscTol: when T is float32: T(1e-5) else: T(1e-9),
    enableDynamicBoundaryGranular: false,
    enableSolidThermalCoupling: false,
    porousUseJacobi: false,
    enableSolidContactConduction: false,
    solidContactThermal: defaultThermalContactModel[T](),
    frictionHeating: defaultFrictionHeatModel[T](),
    radAmbientTemp: T(300),
    solidThermalPicardIters: 48,
  )

proc initMultiPhysicsCoupler*[T: SomeFloat](
  cfg: MultiPhysicsConfig[T] = defaultMultiPhysicsConfig[T]()
): MultiPhysicsCoupler[T] =
  MultiPhysicsCoupler[T](
    cfg: cfg,
    dynGridInit: false,
    raContacts: newSeqOfCap[RaContact[T]](128),
    raWarmPrev: newSeqOfCap[RaWarmEntry[T]](128),
    raWarmCurr: newSeqOfCap[RaWarmEntry[T]](128),
    saContacts: newSeqOfCap[SaContact[T]](256),
    saWarmPrev: newSeqOfCap[SaWarmEntry[T]](256),
    saWarmCurr: newSeqOfCap[SaWarmEntry[T]](256),
  )

proc setRigidPorousDarcy*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; rigidBindIdx: int; def: DarcyPorousDef[T]
) =
  ## Configures porous Darcy-Forchheimer drag parameters for a bound rigid body.
  assert rigidBindIdx >= 0 and rigidBindIdx < c.rigidBinds.len, "rigidBindIdx out of range"
  if c.porousRigid.len < c.rigidBinds.len:
    let oldLen = c.porousRigid.len
    c.porousRigid.setLen(c.rigidBinds.len)
    for r in oldLen ..< c.porousRigid.len:
      c.porousRigid[r] = defaultDarcyPorous[T]()
  c.porousRigid[rigidBindIdx] = def

type
  PorousMediumParams*[T: SomeFloat] = DarcyPorousDef[T]

proc hasActivePorousRigid*[T: SomeFloat](c: MultiPhysicsCoupler[T]): bool {.inline.} =
  for r in 0 ..< min(c.porousRigid.len, c.rigidBinds.len):
    if c.porousRigid[r].kind != dpkNone:
      return true
  false

proc setSoftPorousDarcy*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; softBindIdx: int; def: DarcyPorousDef[T]
) =
  ## Configures porous Darcy-Forchheimer drag parameters for a bound soft body.
  assert softBindIdx >= 0 and softBindIdx < c.softBinds.len, "softBindIdx out of range"
  if c.porousSoft.len < c.softBinds.len:
    let oldLen = c.porousSoft.len
    c.porousSoft.setLen(c.softBinds.len)
    for s in oldLen ..< c.porousSoft.len:
      c.porousSoft[s] = defaultDarcyPorous[T]()
  c.porousSoft[softBindIdx] = def

proc hasActivePorousSoft*[T: SomeFloat](c: MultiPhysicsCoupler[T]): bool {.inline.} =
  for s in 0 ..< min(c.porousSoft.len, c.softBinds.len):
    if c.porousSoft[s].kind != dpkNone:
      return true
  false

proc setArtPorousDarcy*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; artBindIdx: int; def: DarcyPorousDef[T]
) =
  ## Configures porous Darcy-Forchheimer drag parameters for a bound articulation.
  assert artBindIdx >= 0 and artBindIdx < c.artBinds.len, "artBindIdx out of range"
  if c.porousArt.len < c.artBinds.len:
    let oldLen = c.porousArt.len
    c.porousArt.setLen(c.artBinds.len)
    for a in oldLen ..< c.porousArt.len:
      c.porousArt[a] = defaultDarcyPorous[T]()
  c.porousArt[artBindIdx] = def

proc hasActivePorousArt*[T: SomeFloat](c: MultiPhysicsCoupler[T]): bool {.inline.} =
  for a in 0 ..< min(c.porousArt.len, c.artBinds.len):
    if c.porousArt[a].kind != dpkNone:
      return true
  false

func worldPointWrenchInLink[T: SomeFloat](xW: SpatialTransform[T]; pt, fWorld: Vec3[T]): SpatialVec[T] {.inline.} =
  let rWorld = pt - xW.r
  spatialVec(xW.E * cross(rWorld, fWorld), xW.E * fWorld)

func linkPointVelocityWorld[T: SomeFloat](xW: SpatialTransform[T]; vLink: SpatialVec[T]; pt: Vec3[T]): Vec3[T] {.inline.} =
  let eT = transpose(xW.E)
  let wW = eT * vLink.ang
  let v0W = eT * vLink.lin
  v0W + cross(wW, pt - xW.r)

func mat6MulSpatial[T: SomeFloat](k: Mat6[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  let a = [f.ang.x, f.ang.y, f.ang.z, f.lin.x, f.lin.y, f.lin.z]
  var o: array[6, T]
  for r in 0 ..< 6:
    o[r] = k[r][0]*a[0] + k[r][1]*a[1] + k[r][2]*a[2] + k[r][3]*a[3] + k[r][4]*a[4] + k[r][5]*a[5]
  spatialVec(vec3(o[0], o[1], o[2]), vec3(o[3], o[4], o[5]))


proc registerRigid*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  w: PhysicsWorld[T];
  f: PbfFluidSystem[T];
  h: BodyHandle;
  insetHalfSpacing: bool = true;
) =
  let dIdx = w.arena.denseIndex(h)
  if dIdx < 0: return
  template sim(): untyped = w.arena.sims[dIdx]
  let localPts = sampleConvexShapeBoundary(sim.shape, f.cfg.particleSpacing, insetHalfSpacing)
  let psi = computeAkinciPsi(localPts, f.kernel, f.cfg.restDensity)
  var maxR2 = T(0)
  for p in localPts:
    let r2 = lengthSq(p)
    if r2 > maxR2: maxR2 = r2
  c.rMaxLocalRad.add(sqrt(maxR2))
  c.rigidBinds.add(FluidRigidBinding[T](
    handle: h, localPts: localPts, psi: psi, insetHalfSpacing: insetHalfSpacing
  ))

proc registerSoft*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  sb: SoftBody[T];
  f: PbfFluidSystem[T];
  sampleKind: SoftSampleKind = sskTriCentroid;
  insetDistance: T = T(-1);
) =
  c.softBinds.add(buildSoftFluidBinding(sb, f, sampleKind, insetDistance))

proc registerArt*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  art: Articulation[T];
  f: PbfFluidSystem[T];
  insetHalfSpacing: bool = true;
  useCrossLinks: bool = true;
) =
  var tmp = initFluidArticulationCoupler[T]()
  discard tmp.registerArticulation(art, f, insetHalfSpacing, useCrossLinks)
  var linkRads = newSeq[T](tmp.bindings[0].links.len)
  for l in 0 ..< tmp.bindings[0].links.len:
    var maxR2 = T(0)
    for p in tmp.bindings[0].links[l].localPts:
      let r2 = lengthSq(p)
      if r2 > maxR2: maxR2 = r2
    linkRads[l] = sqrt(maxR2)
  c.artLinkMaxRad.add(linkRads)
  c.artBinds.add(tmp.bindings[0])

proc defaultSolidThermal*[T: SomeFloat](): SolidThermalState[T] =
  SolidThermalState[T](
    enabled: false,
    temp: T(293.15),
    heatCapacity: T(0),
    conductivity: T(0),
    expansionModel: defaultThermalExpansionModel[T](),
    thermoMode: thmDiscreteEnthalpy,
    useMayerComp: true,
  )

proc setRigidThermal*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; rigidBindIdx: int; st: SolidThermalState[T]
) =
  if rigidBindIdx < 0: return
  if c.rigidThermal.len <= rigidBindIdx:
    let oldLen = c.rigidThermal.len
    c.rigidThermal.setLen(rigidBindIdx + 1)
    for k in oldLen ..< c.rigidThermal.len: c.rigidThermal[k] = defaultSolidThermal[T]()
  c.rigidThermal[rigidBindIdx] = st

proc setSoftThermal*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; softBindIdx: int; st: SolidThermalState[T]
) =
  if softBindIdx < 0: return
  if c.softThermal.len <= softBindIdx:
    let oldLen = c.softThermal.len
    c.softThermal.setLen(softBindIdx + 1)
    for k in oldLen ..< c.softThermal.len: c.softThermal[k] = defaultSolidThermal[T]()
  c.softThermal[softBindIdx] = st

proc setArtLinkThermal*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; artBindIdx, linkIdx: int; st: SolidThermalState[T]
) =
  if artBindIdx < 0 or linkIdx < 0: return
  if c.artLinkThermal.len <= artBindIdx:
    c.artLinkThermal.setLen(artBindIdx + 1)
  if c.artLinkThermal[artBindIdx].len <= linkIdx:
    let oldLen = c.artLinkThermal[artBindIdx].len
    c.artLinkThermal[artBindIdx].setLen(linkIdx + 1)
    for k in oldLen ..< c.artLinkThermal[artBindIdx].len:
      c.artLinkThermal[artBindIdx][k] = defaultSolidThermal[T]()
  c.artLinkThermal[artBindIdx][linkIdx] = st


proc hasAnyEnabledSolidThermal*[T: SomeFloat](c: MultiPhysicsCoupler[T]): bool {.inline.} =
  ## True if any registered rigid, soft, or articulation link has an enabled solid thermal state.
  for st in c.rigidThermal:
    if st.enabled: return true
  for st in c.softThermal:
    if st.enabled: return true
  for arr in c.artLinkThermal:
    for st in arr:
      if st.enabled: return true
  false

proc hasAnyThermalFriction*[T: SomeFloat](c: MultiPhysicsCoupler[T]): bool {.inline.} =
  ## True if any registered enabled solid has an active temperature-dependent friction model.
  for st in c.rigidThermal:
    if st.enabled and st.frictionModel.kind != tfmNone: return true
  for st in c.softThermal:
    if st.enabled and st.frictionModel.kind != tfmNone: return true
  for arr in c.artLinkThermal:
    for st in arr:
      if st.enabled and st.frictionModel.kind != tfmNone: return true
  false

proc hasAnyThermalSoftening*[T: SomeFloat](c: MultiPhysicsCoupler[T]): bool {.inline.} =
  ## True if any registered enabled soft body has an active thermal softening model.
  for st in c.softThermal:
    if st.enabled and st.softeningModel.kind != tsmNone: return true
  false

proc hasAnyThermalExpansion*[T: SomeFloat](c: MultiPhysicsCoupler[T]): bool {.inline.} =
  ## True if any registered enabled soft body has an active thermal expansion model.
  for st in c.softThermal:
    if st.enabled and st.expansionModel.kind != texNone and st.expansionModel.alphaL != T(0): return true
  false

proc hasAnySoftThermoelastic*[T: SomeFloat](c: MultiPhysicsCoupler[T]): bool {.inline.} =
  ## True if any registered enabled soft body has active softening, thermal expansion, or Helmholtz coupling.
  for st in c.softThermal:
    if st.enabled and (
      st.softeningModel.kind != tsmNone or
      (st.expansionModel.kind != texNone and st.expansionModel.alphaL != T(0)) or
      st.thermoMode == thmHelmholtzThermoelastic
    ):
      return true
  false

proc hasAnySolidRadiation*[T: SomeFloat](c: MultiPhysicsCoupler[T]): bool {.inline.} =
  ## True if any gray-body radiative edge or ambient radiative exchange area is active.
  if c.solidRadiativeEdges.len > 0:
    return true
  for st in c.rigidThermal:
    if st.enabled and st.radAmbientExchange > T(0): return true
  for st in c.softThermal:
    if st.enabled and st.radAmbientExchange > T(0): return true
  for arr in c.artLinkThermal:
    for st in arr:
      if st.enabled and st.radAmbientExchange > T(0): return true
  false

proc hasAnyArchardWear*[T: SomeFloat](c: MultiPhysicsCoupler[T]): bool {.inline.} =
  ## True if any registered solid has active passive Archard wear telemetry.
  for st in c.rigidThermal:
    if st.wearCoeff > T(0) and st.hardness0 > T(0): return true
  for st in c.softThermal:
    if st.wearCoeff > T(0) and st.hardness0 > T(0): return true
  for arr in c.artLinkThermal:
    for st in arr:
      if st.wearCoeff > T(0) and st.hardness0 > T(0): return true
  false

proc updateSoftRefStrainEnergies*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; softs: openArray[SoftBody[T]]
) =
  ## Updates pre-allocated reference SNH strain energy W_0(F) for soft bodies with thermal softening.
  let ns = softs.len
  if c.softRefStrainEnergy.len < ns:
    c.softRefStrainEnergy.setLen(ns)
  for s in 0 ..< ns:
    if s < c.softThermal.len and c.softThermal[s].enabled and c.softThermal[s].softeningModel.kind != tsmNone:
      c.softRefStrainEnergy[s] = evalSoftBodyRefStrainEnergy(softs[s])
    else:
      c.softRefStrainEnergy[s] = T(0)

proc syncSoftThermoStrainPrev*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; softs: openArray[SoftBody[T]]
) =
  ## Seeds both softStrainPrev and softStrainCurr from the current soft-body geometry.
  ## Useful before prescribed-deformation adiabatic thermoelastic tests (KELV-1, GJ-1).
  let ns = softs.len
  if c.softStrainPrev.len < ns: c.softStrainPrev.setLen(ns)
  if c.softStrainCurr.len < ns: c.softStrainCurr.setLen(ns)
  if c.softStrainPrevValid.len < ns: c.softStrainPrevValid.setLen(ns)
  if c.softMu0.len < ns: c.softMu0.setLen(ns)
  if c.softLam0.len < ns: c.softLam0.setLen(ns)
  for s in 0 ..< ns:
    let sum = computeSnhStrainSummary(softs[s])
    c.softStrainPrev[s] = sum
    c.softStrainCurr[s] = sum
    c.softStrainPrevValid[s] = true
    c.softMu0[s] = float64(softs[s].snhMu)
    c.softLam0[s] = float64(softs[s].snhLambda)

proc updateSoftThermoSummaries*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; softs: openArray[SoftBody[T]]
) =
  ## Updates per-soft-body SNH strain summaries (for thmHelmholtzThermoelastic) and
  ## reference strain energies (for thmDiscreteEnthalpy) with zero steady-state allocations.
  let ns = softs.len
  if c.softRefStrainEnergy.len < ns: c.softRefStrainEnergy.setLen(ns)
  if c.softStrainPrev.len < ns: c.softStrainPrev.setLen(ns)
  if c.softStrainCurr.len < ns: c.softStrainCurr.setLen(ns)
  if c.softStrainPrevValid.len < ns: c.softStrainPrevValid.setLen(ns)
  if c.softMu0.len < ns: c.softMu0.setLen(ns)
  if c.softLam0.len < ns: c.softLam0.setLen(ns)
  for s in 0 ..< ns:
    if s < c.softThermal.len and c.softThermal[s].enabled:
      if c.softThermal[s].thermoMode == thmHelmholtzThermoelastic:
        let sum = computeSnhStrainSummary(softs[s])
        c.softStrainCurr[s] = sum
        c.softMu0[s] = float64(softs[s].snhMu)
        c.softLam0[s] = float64(softs[s].snhLambda)
        if not c.softStrainPrevValid[s]:
          c.softStrainPrev[s] = sum
          c.softStrainPrevValid[s] = true
        c.softRefStrainEnergy[s] = T(0)
      elif c.softThermal[s].softeningModel.kind != tsmNone:
        c.softRefStrainEnergy[s] = evalSoftBodyRefStrainEnergy(softs[s])
      else:
        c.softRefStrainEnergy[s] = T(0)
    else:
      c.softRefStrainEnergy[s] = T(0)

proc applyRadiativeExchangeMatrix[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  n: int;
  getSurf: proc(idx: int; ctx: pointer): tuple[kind: uint8, own, sub: int32] {.nimcall.};
  surfCtx: pointer;
  wMat, wAmb: openArray[T];
) =
  ## Split-face-safe zero-alloc aggregation of patch-level W and w_a onto bulk solid thermal DOFs.
  ## Zeroes radAmbientExchange on participating solids first, accumulates += wAmb[i], skips same-solid
  ## self-pairs, and merges multi-patch pairs into one canonical ascending SolidRadiativeEdge per pair.
  c.solidRadiativeEdges.setLen(0)
  for i in 0 ..< n:
    let s = getSurf(i, surfCtx)
    let o = int(s.own)
    if o < 0: continue
    if s.kind == MpKindRigid:
      if o < c.rigidThermal.len: c.rigidThermal[o].radAmbientExchange = T(0)
    elif s.kind == MpKindSoft:
      if o < c.softThermal.len: c.softThermal[o].radAmbientExchange = T(0)
    else:
      let l = int(s.sub)
      if o < c.artLinkThermal.len and l >= 0 and l < c.artLinkThermal[o].len:
        c.artLinkThermal[o][l].radAmbientExchange = T(0)
  for i in 0 ..< n:
    let s = getSurf(i, surfCtx)
    let o = int(s.own)
    if o < 0: continue
    if s.kind == MpKindRigid:
      if o < c.rigidThermal.len: c.rigidThermal[o].radAmbientExchange += wAmb[i]
    elif s.kind == MpKindSoft:
      if o < c.softThermal.len: c.softThermal[o].radAmbientExchange += wAmb[i]
    else:
      let l = int(s.sub)
      if o < c.artLinkThermal.len and l >= 0 and l < c.artLinkThermal[o].len:
        c.artLinkThermal[o][l].radAmbientExchange += wAmb[i]
  for i in 0 ..< n:
    let sA = getSurf(i, surfCtx)
    if sA.own < 0: continue
    for j in (i + 1) ..< n:
      let wij = wMat[i * n + j]
      if wij <= T(0): continue
      let sB = getSurf(j, surfCtx)
      if sB.own < 0: continue
      if sA.kind == sB.kind and sA.own == sB.own and sA.sub == sB.sub:
        continue
      var a = sA; var b = sB
      if (b.kind < a.kind) or (b.kind == a.kind and b.own < a.own) or
         (b.kind == a.kind and b.own == a.own and b.sub < a.sub):
        swap(a, b)
      var found = false
      for ei in 0 ..< c.solidRadiativeEdges.len:
        if c.solidRadiativeEdges[ei].kindA == a.kind and
           c.solidRadiativeEdges[ei].ownA == a.own and
           c.solidRadiativeEdges[ei].subA == a.sub and
           c.solidRadiativeEdges[ei].kindB == b.kind and
           c.solidRadiativeEdges[ei].ownB == b.own and
           c.solidRadiativeEdges[ei].subB == b.sub:
          c.solidRadiativeEdges[ei].wRad += wij
          found = true
          break
      if not found:
        c.solidRadiativeEdges.add(SolidRadiativeEdge[T](
          kindA: a.kind, ownA: a.own, subA: a.sub,
          kindB: b.kind, ownB: b.own, subB: b.sub,
          wRad: wij,
          nodeA: -1'i32, nodeB: -1'i32,
          tA: T(0), tB: T(0),
        ))

proc setRadiativeEnclosure*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  surfaces: openArray[tuple[kind: uint8, own, sub: int32]];
  areas: openArray[T];
  emissivity: openArray[T];
  rawF: openArray[T];
  closedEnclosure: bool;
  maxSinkhornIters: int = 200;
  sinkhornTol: float64 = 1e-13;
): bool =
  ## Projects raw view factors via Sinkhorn-Knopp, builds the symmetrized Gebhart-Oppenheim
  ## gray-body exchange matrix W & ambient vector w_a, populates solidRadiativeEdges
  ## (with split-face pair aggregation), and accumulates radAmbientExchange on participating solids.
  let n = surfaces.len
  c.solidRadiativeEdges.setLen(0)
  if n == 0:
    return true
  if areas.len < n or emissivity.len < n or rawF.len < n * n:
    return false
  var symS: seq[T]
  discard projectSymmetricViewFactors(areas, rawF, n, closedEnclosure, symS, maxSinkhornIters, sinkhornTol)
  var wMat, wAmb: seq[T]
  if not buildGrayBodyExchangeMatrix(areas, emissivity, symS, n, wMat, wAmb):
    return false
  proc getStaticSurf(idx: int; ctx: pointer): tuple[kind: uint8, own, sub: int32] {.nimcall.} =
    let arr = cast[ptr UncheckedArray[tuple[kind: uint8, own, sub: int32]]](ctx)
    arr[idx]
  applyRadiativeExchangeMatrix(c, n, getStaticSurf, cast[pointer](unsafeAddr surfaces[0]), wMat, wAmb)
  true


proc solidThermalProps[T: SomeFloat](
  c: MultiPhysicsCoupler[T]; kind: uint8; own, sub: int32
): tuple[enabled: bool, k, temp, cap, qs, eff: T]

proc addSoftBodyTrianglePatches*[T: SomeFloat](
  patches: var seq[RadiativePatch[T]];
  sb: SoftBody[T];
  tris: openArray[array[3, int32]];
  emissivity: T;
  softOwn: int32;
  doubleSided: bool = false;
) =
  ## Slice 28: appends one rpkTriangle patch per surface triangle of a SoftBody,
  ## bound to its vertex indices for zero-alloc sync. doubleSided adds the reversed
  ## winding (v0, v2, v1) sharing the same thermal DOF (thin cloth shields).
  for t in tris:
    let a = t[0]; let b = t[1]; let c = t[2]
    if int(a) >= sb.localPos.len or int(b) >= sb.localPos.len or int(c) >= sb.localPos.len: continue
    let o = sb.origin
    patches.add(initTrianglePatch(o + sb.localPos[a], o + sb.localPos[b], o + sb.localPos[c],
      emissivity, MpKindSoft, softOwn, 0'i32, [a, b, c]))
    if doubleSided:
      patches.add(initTrianglePatch(o + sb.localPos[a], o + sb.localPos[c], o + sb.localPos[b],
        emissivity, MpKindSoft, softOwn, 0'i32, [a, c, b]))

proc populateVoxelMediaGridFromPbf*[T: SomeFloat](
  g: var VoxelMediaGrid[T];
  f: PbfFluidSystem[T];
  kappaOccupied: T;
  zoneAxis: int = 2;
  zoneSplit: T = T(0);
  kappaOccupied1: T = T(-1);
  occupancyThreshold: int32 = 1'i32;
) =
  ## Slice 28: rasterizes live PBF particles into the voxel grid. Cells containing at
  ## least occupancyThreshold particles become participating with kappaOccupied
  ## (zone 0) or kappaOccupied1 (zone 1, coordinate along zoneAxis >= zoneSplit);
  ## empty cells are transparent. zoneAxis < 0 assigns all cells to zone 0.
  let nc = g.nx * g.ny * g.nz
  if g.countBuf.len < nc: g.countBuf.setLen(nc)
  for c in 0 ..< nc: g.countBuf[c] = 0'i32
  for i in 0 ..< f.pos.len:
    let p = f.pos[i]
    if p.x < g.bMin.x or p.y < g.bMin.y or p.z < g.bMin.z or
       p.x > g.bMax.x or p.y > g.bMax.y or p.z > g.bMax.z:
      continue
    inc g.countBuf[voxelCellIndex(g, p)]
  let k1 = if kappaOccupied1 >= T(0): kappaOccupied1 else: kappaOccupied
  for iz in 0 ..< g.nz:
    for iy in 0 ..< g.ny:
      for ix in 0 ..< g.nx:
        let c = (iz * g.ny + iy) * g.nx + ix
        var zone = 0'i32
        if zoneAxis >= 0 and g.mZones > 1:
          let cc = case zoneAxis
            of 0: g.bMin.x + (T(ix) + T(0.5)) / g.invCell.x
            of 1: g.bMin.y + (T(iy) + T(0.5)) / g.invCell.y
            else: g.bMin.z + (T(iz) + T(0.5)) / g.invCell.z
          if cc >= zoneSplit: zone = 1'i32
        g.zoneId[c] = zone
        if g.countBuf[c] >= occupancyThreshold:
          g.kappa[c] = if zone == 0'i32: max(T(0), kappaOccupied) else: max(T(0), k1)
        else:
          g.kappa[c] = T(0)

proc rasterizeFluidVaporToVoxelGrid*[T: SomeFloat](
  g: var VoxelMediaGrid[T];
  enc: var DynamicRadiativeEnclosure[T];
  f: PbfFluidSystem[T];
  vo: VaporOpticalDef[T];
  vp: VaporPlumeDef[T];
  zoneAxis: int = 2;
  zoneSplit: T = T(0);
): bool =
  ## Slice 29: zero-alloc rasterization of PBF vapor void fraction alpha_v into
  ## VoxelMediaGrid.kappa via evalVaporOpticalKappa(vo, alphaBar_c). Flips
  ## enc.mediaDirty = true and returns true only on first call or when
  ## max_c |dKappa_c| > vo.kappaDirtyEps.
  let nc = g.nx * g.ny * g.nz
  if g.countBuf.len < nc: g.countBuf.setLen(nc)
  if g.alphaSumBuf.len < nc: g.alphaSumBuf.setLen(nc)
  if g.prevKappaBuf.len < nc: g.prevKappaBuf.setLen(nc)
  for c in 0 ..< nc:
    g.countBuf[c] = 0'i32
    g.alphaSumBuf[c] = T(0)
  let hasVf = f.vaporFrac.len == f.pos.len
  for i in 0 ..< f.pos.len:
    let p = f.pos[i]
    if p.x < g.bMin.x or p.y < g.bMin.y or p.z < g.bMin.z or
       p.x > g.bMax.x or p.y > g.bMax.y or p.z > g.bMax.z:
      continue
    let cIdx = voxelCellIndex(g, p)
    inc g.countBuf[cIdx]
    let fv = if hasVf: f.vaporFrac[i] else: T(0)
    g.alphaSumBuf[cIdx] += evalVoidFraction(fv, vp.rhoL, vp.rhoV, vp.slipRatio)
  var maxDk = T(0)
  for iz in 0 ..< g.nz:
    for iy in 0 ..< g.ny:
      for ix in 0 ..< g.nx:
        let c = (iz * g.ny + iy) * g.nx + ix
        var zone = 0'i32
        if zoneAxis >= 0 and g.mZones > 1:
          let cc = case zoneAxis
            of 0: g.bMin.x + (T(ix) + T(0.5)) / g.invCell.x
            of 1: g.bMin.y + (T(iy) + T(0.5)) / g.invCell.y
            else: g.bMin.z + (T(iz) + T(0.5)) / g.invCell.z
          if cc >= zoneSplit: zone = 1'i32
        g.zoneId[c] = zone
        let kNew = if g.countBuf[c] > 0'i32:
          max(T(0), evalVaporOpticalKappa(vo, g.alphaSumBuf[c] / T(g.countBuf[c])))
        else:
          T(0)
        let dk = abs(kNew - g.prevKappaBuf[c])
        if dk > maxDk: maxDk = dk
        g.kappa[c] = kNew
  if not g.prevKappaValid or maxDk > vo.kappaDirtyEps:
    for c in 0 ..< nc:
      g.prevKappaBuf[c] = g.kappa[c]
    g.prevKappaValid = true
    enc.mediaDirty = true
    return true
  false

proc rasterizeSootAndCloudToVoxelGrid*[T: SomeFloat](
  g: var VoxelMediaGrid[T];
  enc: var DynamicRadiativeEnclosure[T];
  f: PbfFluidSystem[T];
  zoneAxis: int = 2;
  zoneSplit: T = T(0);
): bool =
  ## Slice 32: zero-alloc dual-channel rasterization of PBF soot volume fraction `sootFv`
  ## and particle-cloud volume fraction `partFv` into `g.kappaCont` (band-0-inclusive continuum
  ## absorption) and `g.sigmaScat` (transport-corrected scattering sigma_tr). Flips
  ## `enc.mediaDirty = true` and returns true only on first call or when
  ## max |dKappaCont| > dirtyEps or max |dSigmaScat| > dirtyEps (Trap 7).
  let nc = g.nx * g.ny * g.nz
  if nc <= 0: return false
  if g.countBuf.len < nc: g.countBuf.setLen(nc)
  if g.kappaCont.len < nc: g.kappaCont.setLen(nc)
  if g.sigmaScat.len < nc: g.sigmaScat.setLen(nc)
  if g.prevKappaContBuf.len < nc: g.prevKappaContBuf.setLen(nc)
  if g.prevSigmaScatBuf.len < nc: g.prevSigmaScatBuf.setLen(nc)
  if g.sootSumBuf.len < nc: g.sootSumBuf.setLen(nc)
  if g.partSumBuf.len < nc: g.partSumBuf.setLen(nc)
  if g.tempSumBuf.len < nc: g.tempSumBuf.setLen(nc)
  for c in 0 ..< nc:
    g.countBuf[c] = 0'i32
    g.sootSumBuf[c] = T(0)
    g.partSumBuf[c] = T(0)
    g.tempSumBuf[c] = T(0)
  let nf = f.pos.len
  let hasSoot = f.hasActiveSoot() and f.sootFv.len == nf
  let hasCloud = f.hasActiveParticleCloud() and f.partFv.len == nf
  let hasTemp = f.temp.len == nf
  for i in 0 ..< nf:
    let p = f.pos[i]
    if p.x < g.bMin.x or p.y < g.bMin.y or p.z < g.bMin.z or
       p.x > g.bMax.x or p.y > g.bMax.y or p.z > g.bMax.z:
      continue
    let cIdx = voxelCellIndex(g, p)
    inc g.countBuf[cIdx]
    let tk =
      if hasTemp: f.temp[i]
      elif f.isMultiphase and f.phaseId.len == nf and f.phases.len > 0: f.phases[int(f.phaseId[i])].thermal.tRef
      elif f.cfg.thermal.tRef > T(0): f.cfg.thermal.tRef
      else: T(300.0)
    g.tempSumBuf[cIdx] += tk
    var kC = T(0)
    var sT = T(0)
    if hasSoot:
      let so = f.sootDefOf(i)
      kC += evalSootGrayKappa(so, f.sootFv[i], tk)
    if hasCloud:
      let pc = f.partCloudDefOf(i)
      let opt = evalParticleCloudOptics(pc, f.partFv[i], tk)
      kC += opt.kappaA
      sT += opt.sigmaTr
    g.sootSumBuf[cIdx] += kC
    g.partSumBuf[cIdx] += sT

  var dirtyEps = T(1e30)
  if f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].sootOptical.enabled and f.phases[p].sootOptical.dirtyEps > T(0):
        dirtyEps = min(dirtyEps, f.phases[p].sootOptical.dirtyEps)
      if f.phases[p].particleCloud.enabled and f.phases[p].particleCloud.dirtyEps > T(0):
        dirtyEps = min(dirtyEps, f.phases[p].particleCloud.dirtyEps)
  else:
    if f.cfg.sootOptical.enabled and f.cfg.sootOptical.dirtyEps > T(0):
      dirtyEps = min(dirtyEps, f.cfg.sootOptical.dirtyEps)
    if f.cfg.particleCloud.enabled and f.cfg.particleCloud.dirtyEps > T(0):
      dirtyEps = min(dirtyEps, f.cfg.particleCloud.dirtyEps)
  if dirtyEps > T(1e20): dirtyEps = T(1e-3)

  var maxDkCont = T(0)
  var maxDsig = T(0)
  for iz in 0 ..< g.nz:
    for iy in 0 ..< g.ny:
      for ix in 0 ..< g.nx:
        let c = (iz * g.ny + iy) * g.nx + ix
        var zone = 0'i32
        if zoneAxis >= 0 and g.mZones > 1:
          let cc = case zoneAxis
            of 0: g.bMin.x + (T(ix) + T(0.5)) / g.invCell.x
            of 1: g.bMin.y + (T(iy) + T(0.5)) / g.invCell.y
            else: g.bMin.z + (T(iz) + T(0.5)) / g.invCell.z
          if cc >= zoneSplit: zone = 1'i32
        g.zoneId[c] = zone
        let cnt = g.countBuf[c]
        let kNew = if cnt > 0'i32: max(T(0), g.sootSumBuf[c] / T(cnt)) else: T(0)
        let sNew = if cnt > 0'i32: max(T(0), g.partSumBuf[c] / T(cnt)) else: T(0)
        let dk = abs(kNew - g.prevKappaContBuf[c])
        let ds = abs(sNew - g.prevSigmaScatBuf[c])
        if dk > maxDkCont: maxDkCont = dk
        if ds > maxDsig: maxDsig = ds
        g.kappaCont[c] = kNew
        g.sigmaScat[c] = sNew

  if not g.prevContValid or maxDkCont > dirtyEps or maxDsig > dirtyEps:
    for c in 0 ..< nc:
      g.prevKappaContBuf[c] = g.kappaCont[c]
      g.prevSigmaScatBuf[c] = g.sigmaScat[c]
    g.prevContValid = true
    enc.mediaDirty = true
    return true
  false

proc fluidParticleVolume[T: SomeFloat](f: PbfFluidSystem[T]; i: int): T {.inline.} =
  let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
  let rho0i = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
  let rhoi = if i < f.scratch.rho.len and f.scratch.rho[i] > T(0): max(f.scratch.rho[i], T(0.25) * rho0i) else: rho0i
  mi / rhoi

proc assignFluidRadiativeZones[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: PbfFluidSystem[T];
  enc: DynamicRadiativeEnclosure[T];
  zoneAxis: int = 2;
  zoneSplit: T = T(0);
) =
  ## Slice 28: assigns each fluid particle to a participating zone (grid zone of its voxel
  ## when a voxel grid is attached, else by zoneAxis/zoneSplit) and computes volume weights.
  let nf = f.pos.len
  let mz = max(1, if enc.mediaKappa > T(0) or enc.voxelGrid != nil: enc.mZones else: 1)
  if c.fluidRadZoneOf.len < nf: c.fluidRadZoneOf.setLen(nf)
  if c.fluidRadOmega.len < nf: c.fluidRadOmega.setLen(nf)
  for i in 0 ..< nf:
    var z = 0'i32
    if enc.voxelGrid != nil:
      let g = enc.voxelGrid  # pointer access: avoid copying the grid's seqs (zero-alloc)
      z = g.zoneId[voxelCellIndex(g[], f.pos[i])]
    elif mz > 1 and zoneAxis >= 0:
      let cc = if zoneAxis == 0: f.pos[i].x elif zoneAxis == 1: f.pos[i].y else: f.pos[i].z
      if cc >= zoneSplit: z = 1'i32
    if z < 0 or int(z) >= mz: z = 0'i32
    c.fluidRadZoneOf[i] = z
  var zoneVol: array[MaxParticipatingZones, float64]
  doAssert mz <= MaxParticipatingZones
  for i in 0 ..< nf:
    zoneVol[int(c.fluidRadZoneOf[i])] += float64(fluidParticleVolume(f, i))
  for i in 0 ..< nf:
    let zv = zoneVol[int(c.fluidRadZoneOf[i])]
    c.fluidRadOmega[i] = if zv > 0.0: T(float64(fluidParticleVolume(f, i)) / zv) else: T(0)
  c.fluidRadZones = mz

proc solidNodeSlotOf[T: SomeFloat](c: MultiPhysicsCoupler[T]; kind: uint8; own, sub: int32): int {.inline.} =
  ## Dynamic solid thermal node index (heatCapacity > 0) or -1.
  let o = int(own)
  if o < 0: return -1
  if kind == MpKindRigid:
    if o < c.thermRigidNodeIdx.len: int(c.thermRigidNodeIdx[o]) else: -1
  elif kind == MpKindSoft:
    if o < c.thermSoftNodeIdx.len: int(c.thermSoftNodeIdx[o]) else: -1
  else:
    if o < c.thermArtNodeIdx.len and sub >= 0 and int(sub) < c.thermArtNodeIdx[o].len: int(c.thermArtNodeIdx[o][sub]) else: -1

proc buildFluidRadiativeCoupling[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: PbfFluidSystem[T];
  enc: DynamicRadiativeEnclosure[T];
) =
  ## Slice 28: distributes participating-media SG / GA exchange areas onto fluid particles
  ## by volume weights omega_p and maps solid patches onto dynamic solid nodes.
  let nf = f.pos.len
  let n = enc.patches.len
  let mz = max(1, c.fluidRadZones)
  let nNodes = c.thermSolidKind.len
  c.fluidRadWallW.setLen(nf * nNodes)
  for k in 0 ..< nf * nNodes: c.fluidRadWallW[k] = T(0)
  c.fluidRadDirW.setLen(nf); c.fluidRadDirT4.setLen(nf); c.fluidRadAmbW.setLen(nf)
  for i in 0 ..< nf:
    c.fluidRadDirW[i] = T(0); c.fluidRadDirT4[i] = T(0); c.fluidRadAmbW[i] = T(0)
  c.fluidRadGG.setLen(mz * mz)
  for k in 0 ..< mz * mz:
    c.fluidRadGG[k] = if k < enc.outGG.len: enc.outGG[k] else: T(0)
  c.fluidRadPatches = n
  c.fluidRadPatchSG.setLen(n * mz)
  for pi in 0 ..< n:
    for z in 0 ..< mz:
      c.fluidRadPatchSG[pi * mz + z] = if pi * mz + z < enc.outSG.len: enc.outSG[pi * mz + z] else: T(0)
  c.fluidRadPatchGA.setLen(mz)
  for z in 0 ..< mz:
    c.fluidRadPatchGA[z] = if z < enc.outGA.len: enc.outGA[z] else: T(0)
  c.fluidRadPatchKind.setLen(n); c.fluidRadPatchOwn.setLen(n); c.fluidRadPatchSub.setLen(n)
  for pi in 0 ..< n:
    c.fluidRadPatchKind[pi] = enc.patches[pi].thermalKind
    c.fluidRadPatchOwn[pi] = enc.patches[pi].thermalOwn
    c.fluidRadPatchSub[pi] = enc.patches[pi].thermalSub
  if nf == 0 or n == 0:
    c.fluidRadActive = false
    return
  for pi in 0 ..< n:
    let pk = c.fluidRadPatchKind[pi]; let po = c.fluidRadPatchOwn[pi]; let ps = c.fluidRadPatchSub[pi]
    if po < 0: continue
    let slot = solidNodeSlotOf(c, pk, po, ps)
    let props = solidThermalProps(c, pk, po, ps)
    let t4 = props.temp * props.temp * props.temp * props.temp
    for i in 0 ..< nf:
      let z = int(c.fluidRadZoneOf[i])
      let w = c.fluidRadPatchSG[pi * mz + z] * c.fluidRadOmega[i]
      if w <= T(0): continue
      if slot >= 0:
        c.fluidRadWallW[i * nNodes + slot] += w
      elif props.enabled:
        c.fluidRadDirW[i] += w
        c.fluidRadDirT4[i] += w * t4
  for i in 0 ..< nf:
    let z = int(c.fluidRadZoneOf[i])
    if z < c.fluidRadPatchGA.len:
      c.fluidRadAmbW[i] += c.fluidRadPatchGA[z] * c.fluidRadOmega[i]
  if c.radWsgg.nAbsBands > 0:
    let nB = c.radWsgg.nAbsBands + 1
    let wallLen = nf * nNodes * MaxWsggBands
    if c.fluidRadWallBandW.len < wallLen: c.fluidRadWallBandW.setLen(wallLen)
    for k in 0 ..< wallLen: c.fluidRadWallBandW[k] = T(0)
    let ambLen = nf * MaxWsggBands
    if c.fluidRadAmbBandW.len < ambLen: c.fluidRadAmbBandW.setLen(ambLen)
    for k in 0 ..< ambLen: c.fluidRadAmbBandW[k] = T(0)
    let sAmbLen = nNodes * MaxWsggBands
    if c.solidRadAmbBandW.len < sAmbLen: c.solidRadAmbBandW.setLen(sAmbLen)
    for k in 0 ..< sAmbLen: c.solidRadAmbBandW[k] = T(0)
    for pi in 0 ..< n:
      let pk = c.fluidRadPatchKind[pi]; let po = c.fluidRadPatchOwn[pi]; let ps = c.fluidRadPatchSub[pi]
      if po < 0: continue
      let slot = solidNodeSlotOf(c, pk, po, ps)
      if slot >= 0:
        for b in 0 ..< nB:
          if b * n + pi < c.solidRadPatchAmbBand.len:
            c.solidRadAmbBandW[slot * MaxWsggBands + b] += c.solidRadPatchAmbBand[b * n + pi]
        for i in 0 ..< nf:
          let z = int(c.fluidRadZoneOf[i])
          let om = c.fluidRadOmega[i]
          let base = (i * nNodes + slot) * MaxWsggBands
          for b in 0 ..< nB:
            let sgIdx = b * n * mz + pi * mz + z
            if sgIdx < c.fluidRadPatchSGBand.len:
              c.fluidRadWallBandW[base + b] += c.fluidRadPatchSGBand[sgIdx] * om
    for i in 0 ..< nf:
      let z = int(c.fluidRadZoneOf[i])
      let om = c.fluidRadOmega[i]
      for b in 0 ..< nB:
        let gaIdx = b * mz + z
        if gaIdx < c.fluidRadPatchGABand.len:
          c.fluidRadAmbBandW[i * MaxWsggBands + b] += c.fluidRadPatchGABand[gaIdx] * om
  c.fluidRadActive = true

func coupledVaporFracOf[T: SomeFloat](f: PbfFluidSystem[T]; i: int): T {.inline.} =
  if i < f.vaporFrac.len:
    f.vaporFrac[i]
  else:
    let tp = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
    if hasBoilingPhase(tp) and i < f.scratch.thermH0.len:
      evalEnthalpyState3Phase(tp, f.scratch.thermH0[i]).vaporFrac
    else:
      T(0)

func particleSootCloudOptics[T: SomeFloat](
  f: PbfFluidSystem[T]; i: int
): tuple[kCont, sigTr: float64] {.inline.} =
  let nf = f.pos.len
  let so = f.sootDefOf(i)
  let pc = f.partCloudDefOf(i)
  if not so.enabled and not pc.enabled:
    return (0.0, 0.0)
  let tk =
    if i < f.scratch.thermTStar.len and f.scratch.thermTStar[i] > T(0): f.scratch.thermTStar[i]
    elif i < f.temp.len and f.temp[i] > T(0): f.temp[i]
    else: T(300.0)
  var kC = 0.0
  var sT = 0.0
  if so.enabled and f.sootFv.len == nf:
    kC += float64(evalSootGrayKappa(so, f.sootFv[i], tk))
  if pc.enabled and f.partFv.len == nf:
    let opt = evalParticleCloudOptics(pc, f.partFv[i], tk)
    kC += float64(opt.kappaA)
    sT += float64(opt.sigmaTr)
  (kC, sT)

func p1BetaOf[T: SomeFloat](f: PbfFluidSystem[T]; i: int): T {.inline.} =
  ## Slice 28/29/30/32: Rosseland extinction of fluid particle i (vapor-optical, transport-corrected beta_tr, + soot/cloud).
  let vo = if f.isMultiphase: f.phases[int(f.phaseId[i])].vaporOptical else: f.cfg.vaporOptical
  var betaBase = T(0)
  if vo.enabled:
    let vp = if f.isMultiphase: f.phases[int(f.phaseId[i])].vaporPlume else: f.cfg.vaporPlume
    let fv = coupledVaporFracOf(f, i)
    let aV = evalVoidFraction(fv, vp.rhoL, vp.rhoV, vp.slipRatio)
    betaBase = evalVaporOpticalBeta(vo, aV)
  else:
    let pm = if f.isMultiphase: f.phases[int(f.phaseId[i])].participatingMedia else: f.cfg.participatingMedia
    if hasParticipatingP1(pm):
      if pm.extinctionBeta > T(0): betaBase = pm.extinctionBeta
      elif pm.absorptionKappa > T(0) or pm.scatteringSigma > T(0):
        betaBase = evalTransportBeta(pm.absorptionKappa, pm.scatteringSigma, pm.asymmetryG)
  let (kC, sT) = particleSootCloudOptics(f, i)
  if kC > 0.0 or sT > 0.0:
    betaBase + T(kC + sT)
  else:
    betaBase

func p1WsggParamsOf[T: SomeFloat](
  c: MultiPhysicsCoupler[T]; f: PbfFluidSystem[T]; i: int
): tuple[pWc, kCont, sigTr: float64] {.inline.} =
  let pm = if f.isMultiphase: f.phases[int(f.phaseId[i])].participatingMedia else: f.cfg.participatingMedia
  let pWc = if pm.wsgg.nAbsBands > 0: float64(pm.wsgg.pWcDefault) else: float64(c.radWsgg.pWcDefault)
  let sigBase = float64(evalTransportBeta(T(0), pm.scatteringSigma, pm.asymmetryG))
  let (kC, sT) = particleSootCloudOptics(f, i)
  (pWc, kC, if sT > 0.0: sigBase + sT else: sigBase)

func coupledFluxLimOf[T: SomeFloat](f: PbfFluidSystem[T]; i, j: int): bool {.inline.} =
  let pmI = if f.isMultiphase: f.phases[int(f.phaseId[i])].participatingMedia else: f.cfg.participatingMedia
  let pmJ = if f.isMultiphase: f.phases[int(f.phaseId[j])].participatingMedia else: f.cfg.participatingMedia
  let voI = if f.isMultiphase: f.phases[int(f.phaseId[i])].vaporOptical else: f.cfg.vaporOptical
  let voJ = if f.isMultiphase: f.phases[int(f.phaseId[j])].vaporOptical else: f.cfg.vaporOptical
  pmI.enableFluxLimiter or pmJ.enableFluxLimiter or voI.enableFluxLimiter or voJ.enableFluxLimiter

proc rebuildFluidRadiativeCouplingFromSnapshot[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; f: PbfFluidSystem[T]
) =
  ## Re-resolves solid node slots (which are assigned inside the coupled thermal solve).
  let nf = f.pos.len
  let n = c.fluidRadPatches
  let mz = max(1, c.fluidRadZones)
  let nNodes = c.thermSolidKind.len
  if c.fluidRadWallW.len < nf * nNodes: c.fluidRadWallW.setLen(nf * nNodes)
  for k in 0 ..< nf * nNodes: c.fluidRadWallW[k] = T(0)
  if c.fluidRadDirW.len < nf:
    c.fluidRadDirW.setLen(nf); c.fluidRadDirT4.setLen(nf); c.fluidRadAmbW.setLen(nf)
  for i in 0 ..< nf:
    c.fluidRadDirW[i] = T(0); c.fluidRadDirT4[i] = T(0); c.fluidRadAmbW[i] = T(0)
  if nf == 0 or n == 0 or c.fluidRadZoneOf.len < nf: return
  for pi in 0 ..< n:
    let pk = c.fluidRadPatchKind[pi]; let po = c.fluidRadPatchOwn[pi]; let ps = c.fluidRadPatchSub[pi]
    if po < 0: continue
    let slot = solidNodeSlotOf(c, pk, po, ps)
    let props = solidThermalProps(c, pk, po, ps)
    let t4 = props.temp * props.temp * props.temp * props.temp
    for i in 0 ..< nf:
      let z = int(c.fluidRadZoneOf[i])
      let w = c.fluidRadPatchSG[pi * mz + z] * c.fluidRadOmega[i]
      if w <= T(0): continue
      if slot >= 0:
        c.fluidRadWallW[i * nNodes + slot] += w
      elif props.enabled:
        c.fluidRadDirW[i] += w
        c.fluidRadDirT4[i] += w * t4
  for i in 0 ..< nf:
    let z = int(c.fluidRadZoneOf[i])
    if z < c.fluidRadPatchGA.len:
      c.fluidRadAmbW[i] += c.fluidRadPatchGA[z] * c.fluidRadOmega[i]
  if c.radWsgg.nAbsBands > 0:
    let nB = c.radWsgg.nAbsBands + 1
    let wallLen = nf * nNodes * MaxWsggBands
    if c.fluidRadWallBandW.len < wallLen: c.fluidRadWallBandW.setLen(wallLen)
    for k in 0 ..< wallLen: c.fluidRadWallBandW[k] = T(0)
    let ambLen = nf * MaxWsggBands
    if c.fluidRadAmbBandW.len < ambLen: c.fluidRadAmbBandW.setLen(ambLen)
    for k in 0 ..< ambLen: c.fluidRadAmbBandW[k] = T(0)
    let sAmbLen = nNodes * MaxWsggBands
    if c.solidRadAmbBandW.len < sAmbLen: c.solidRadAmbBandW.setLen(sAmbLen)
    for k in 0 ..< sAmbLen: c.solidRadAmbBandW[k] = T(0)
    for pi in 0 ..< n:
      let pk = c.fluidRadPatchKind[pi]; let po = c.fluidRadPatchOwn[pi]; let ps = c.fluidRadPatchSub[pi]
      if po < 0: continue
      let slot = solidNodeSlotOf(c, pk, po, ps)
      if slot >= 0:
        for b in 0 ..< nB:
          if b * n + pi < c.solidRadPatchAmbBand.len:
            c.solidRadAmbBandW[slot * MaxWsggBands + b] += c.solidRadPatchAmbBand[b * n + pi]
        for i in 0 ..< nf:
          let z = int(c.fluidRadZoneOf[i])
          let om = c.fluidRadOmega[i]
          let base = (i * nNodes + slot) * MaxWsggBands
          for b in 0 ..< nB:
            let sgIdx = b * n * mz + pi * mz + z
            if sgIdx < c.fluidRadPatchSGBand.len:
              c.fluidRadWallBandW[base + b] += c.fluidRadPatchSGBand[sgIdx] * om
    for i in 0 ..< nf:
      let z = int(c.fluidRadZoneOf[i])
      let om = c.fluidRadOmega[i]
      for b in 0 ..< nB:
        let gaIdx = b * mz + z
        if gaIdx < c.fluidRadPatchGABand.len:
          c.fluidRadAmbBandW[i * MaxWsggBands + b] += c.fluidRadPatchGABand[gaIdx] * om

proc syncRadiativeEnclosurePoses*[T: SomeFloat](
  c: MultiPhysicsCoupler[T];
  w: PhysicsWorld[T];
  softs: openArray[SoftBody[T]];
  arts: openArray[Articulation[T]];
  enc: var DynamicRadiativeEnclosure[T];
) =
  ## Synchronizes bound radiative patch worldXforms from live rigid/soft/articulation poses.
  for i in 0 ..< enc.patches.len:
    let k = enc.patches[i].thermalKind
    let own = int(enc.patches[i].thermalOwn)
    if own < 0:
      continue
    if k == MpKindRigid:
      if own < c.rigidBinds.len:
        let dIdx = w.arena.denseIndex(c.rigidBinds[own].handle)
        if dIdx >= 0:
          let bodyXf = transform(w.arena.sims[dIdx].rot, w.arena.sims[dIdx].pos)
          enc.patches[i].worldXform = bodyXf * enc.patches[i].localXform
    elif k == MpKindSoft:
      if enc.patches[i].kind == rpkTriangle and enc.patches[i].vertIdx[0] >= 0:
        # Slice 28: zero-alloc direct SoftBody vertex sync for deformable triangle patches
        if own < softs.len:
          let vi = enc.patches[i].vertIdx
          let nvp = softs[own].localPos.len
          if int(vi[0]) < nvp and int(vi[1]) < nvp and int(vi[2]) < nvp:
            let o = softs[own].origin
            updateTrianglePatchGeom(enc.patches[i], o + softs[own].localPos[vi[0]],
                                    o + softs[own].localPos[vi[1]], o + softs[own].localPos[vi[2]])
        continue
      if own < softs.len and softs[own].localPos.len > 0:
        var cen = zeroVec3[T]()
        for p in softs[own].localPos:
          cen = cen + p
        cen = softs[own].origin + cen * (T(1) / T(softs[own].localPos.len))
        let bodyXf = transform(identityQuat[T](), cen)
        enc.patches[i].worldXform = bodyXf * enc.patches[i].localXform
    else:
      let sub = int(enc.patches[i].thermalSub)
      if own < arts.len and sub >= 0 and sub < arts[own].xWorld.len:
        let xW = arts[own].xWorld[sub]
        let bodyXf = transform(toQuat(transpose(xW.E)), xW.r)
        enc.patches[i].worldXform = bodyXf * enc.patches[i].localXform

proc applyDynamicRadiativeEnclosure*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  enc: var DynamicRadiativeEnclosure[T];
  pool: ptr ForkJoinPool = nil;
  forceRefresh: bool = false;
  maxSinkhornIters: int = 500;
  sinkhornTol: float64 = 1e-13;
  f: ptr PbfFluidSystem[T] = nil;
  zoneAxis: int = 2;
  zoneSplit: T = T(0);
): bool =
  ## Refreshes the dynamic BVH radiative enclosure if any patch pose is dirty (or forceRefresh),
  ## and applies the resulting gray-body exchange matrix W & ambient exchange w_a to the coupler
  ## with zero steady-state heap allocations. Returns true if a BVH refresh occurred.
  ## Slice 28: when the enclosure carries participating media and f is given, also builds
  ## the fluid-particle radiative coupling (SG / GG^refl / GA^refl distributed by volume weights).
  let refreshed = refreshDynamicRadiativeEnclosure(enc, pool, forceRefresh, maxSinkhornIters, sinkhornTol)
  let n = enc.patches.len
  if n == 0:
    c.solidRadiativeEdges.setLen(0)
    c.fluidRadActive = false
    return refreshed
  if refreshed or c.lastAppliedRadRefresh != enc.refreshCount:
    proc getDynSurf[U: SomeFloat](idx: int; ctx: pointer): tuple[kind: uint8, own, sub: int32] {.nimcall.} =
      let arr = cast[ptr UncheckedArray[RadiativePatch[U]]](ctx)
      (arr[idx].thermalKind, arr[idx].thermalOwn, arr[idx].thermalSub)
    c.radWsgg = enc.wsgg
    if enclosureIsMultiBand(enc):
      let nB = enc.wsgg.nAbsBands + 1
      # Aggregate per-band solid-solid edges and per-patch ambient snapshot (zero steady-state allocs)
      c.solidRadiativeEdges.setLen(0)
      if c.solidRadPatchAmbBand.len < nB * n: c.solidRadPatchAmbBand.setLen(nB * n)
      for i in 0 ..< n:
        let s = (enc.patches[i].thermalKind, enc.patches[i].thermalOwn, enc.patches[i].thermalSub)
        let o = int(s[1])
        if o >= 0:
          if s[0] == MpKindRigid:
            if o < c.rigidThermal.len: c.rigidThermal[o].radAmbientExchange = T(0)
          elif s[0] == MpKindSoft:
            if o < c.softThermal.len: c.softThermal[o].radAmbientExchange = T(0)
          else:
            let l = int(s[2])
            if o < c.artLinkThermal.len and l >= 0 and l < c.artLinkThermal[o].len:
              c.artLinkThermal[o][l].radAmbientExchange = T(0)
      for i in 0 ..< n:
        var ambSum = T(0)
        for b in 0 ..< nB:
          let v = enc.wAmbBands[b * n + i]
          c.solidRadPatchAmbBand[b * n + i] = v
          ambSum += v
        let s = (enc.patches[i].thermalKind, enc.patches[i].thermalOwn, enc.patches[i].thermalSub)
        let o = int(s[1])
        if o >= 0:
          if s[0] == MpKindRigid:
            if o < c.rigidThermal.len: c.rigidThermal[o].radAmbientExchange += ambSum
          elif s[0] == MpKindSoft:
            if o < c.softThermal.len: c.softThermal[o].radAmbientExchange += ambSum
          else:
            let l = int(s[2])
            if o < c.artLinkThermal.len and l >= 0 and l < c.artLinkThermal[o].len:
              c.artLinkThermal[o][l].radAmbientExchange += ambSum
      for i in 0 ..< n:
        let sA = (kind: enc.patches[i].thermalKind, own: enc.patches[i].thermalOwn, sub: enc.patches[i].thermalSub)
        if sA.own < 0: continue
        for j in (i + 1) ..< n:
          var wSum = T(0)
          var wb: array[MaxWsggBands, T]
          for b in 0 ..< nB:
            let v = enc.wMatBands[b * n * n + i * n + j]
            wb[b] = v
            wSum += v
          if wSum <= T(0): continue
          let sB = (kind: enc.patches[j].thermalKind, own: enc.patches[j].thermalOwn, sub: enc.patches[j].thermalSub)
          if sB.own < 0: continue
          if sA.kind == sB.kind and sA.own == sB.own and sA.sub == sB.sub: continue
          var a = sA; var bS = sB
          if (bS.kind < a.kind) or (bS.kind == a.kind and bS.own < a.own) or
             (bS.kind == a.kind and bS.own == a.own and bS.sub < a.sub):
            swap(a, bS)
          var found = false
          for ei in 0 ..< c.solidRadiativeEdges.len:
            if c.solidRadiativeEdges[ei].kindA == a.kind and
               c.solidRadiativeEdges[ei].ownA == a.own and
               c.solidRadiativeEdges[ei].subA == a.sub and
               c.solidRadiativeEdges[ei].kindB == bS.kind and
               c.solidRadiativeEdges[ei].ownB == bS.own and
               c.solidRadiativeEdges[ei].subB == bS.sub:
              c.solidRadiativeEdges[ei].wRad += wSum
              for bk in 0 ..< nB: c.solidRadiativeEdges[ei].wBand[bk] += wb[bk]
              found = true
              break
          if not found:
            c.solidRadiativeEdges.add(SolidRadiativeEdge[T](
              kindA: a.kind, ownA: a.own, subA: a.sub,
              kindB: bS.kind, ownB: bS.own, subB: bS.sub,
              wRad: wSum, wBand: wb,
              nodeA: -1'i32, nodeB: -1'i32, tA: T(0), tB: T(0),
            ))
      c.lastAppliedRadRefresh = enc.refreshCount
      if (enclosureParticipating(enc) or enclosureIsMultiBand(enc)) and f != nil:
        assignFluidRadiativeZones(c, f[], enc, zoneAxis, zoneSplit)
        buildFluidRadiativeCoupling(c, f[], enc)
        let mz = max(1, c.fluidRadZones)
        if c.fluidRadGGBand.len < nB * mz * mz: c.fluidRadGGBand.setLen(nB * mz * mz)
        for k in 0 ..< nB * mz * mz:
          c.fluidRadGGBand[k] = if k < enc.outGGBands.len: enc.outGGBands[k] else: T(0)
        if c.fluidRadPatchSGBand.len < nB * n * mz: c.fluidRadPatchSGBand.setLen(nB * n * mz)
        for k in 0 ..< nB * n * mz:
          c.fluidRadPatchSGBand[k] = if k < enc.outSGBands.len: enc.outSGBands[k] else: T(0)
        if c.fluidRadPatchGABand.len < nB * mz: c.fluidRadPatchGABand.setLen(nB * mz)
        for k in 0 ..< nB * mz:
          c.fluidRadPatchGABand[k] = if k < enc.outGABands.len: enc.outGABands[k] else: T(0)
      else:
        c.fluidRadActive = false
        c.fluidRadPatches = n
        if c.fluidRadPatchKind.len < n: c.fluidRadPatchKind.setLen(n)
        if c.fluidRadPatchOwn.len < n: c.fluidRadPatchOwn.setLen(n)
        if c.fluidRadPatchSub.len < n: c.fluidRadPatchSub.setLen(n)
        for pi in 0 ..< n:
          c.fluidRadPatchKind[pi] = enc.patches[pi].thermalKind
          c.fluidRadPatchOwn[pi] = enc.patches[pi].thermalOwn
          c.fluidRadPatchSub[pi] = enc.patches[pi].thermalSub
    else:
      applyRadiativeExchangeMatrix(c, n, getDynSurf[T], cast[pointer](unsafeAddr enc.patches[0]), enc.wMat, enc.wAmb)
      c.lastAppliedRadRefresh = enc.refreshCount
      if enclosureParticipating(enc) and f != nil:
        assignFluidRadiativeZones(c, f[], enc, zoneAxis, zoneSplit)
        buildFluidRadiativeCoupling(c, f[], enc)
      elif not enclosureParticipating(enc):
        c.fluidRadActive = false
  refreshed


proc setRigidBoundaryThermalSample*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; rigidBindIdx, sampleIdx: int;
  conductivity, robinH, imposedFlux: T; localNormal: Vec3[T] = zeroVec3[T]()
) =
  ## Slice 24: sets per-sample heterogeneous dynamic thermal properties on a rigid boundary sample.
  if rigidBindIdx < 0 or sampleIdx < 0 or rigidBindIdx >= c.rigidBinds.len: return
  if c.rigidDynTherm.len < c.rigidBinds.len: c.rigidDynTherm.setLen(c.rigidBinds.len)
  if c.rigidDynTherm[rigidBindIdx].len < c.rigidBinds[rigidBindIdx].localPts.len:
    c.rigidDynTherm[rigidBindIdx].setLen(c.rigidBinds[rigidBindIdx].localPts.len)
  if sampleIdx >= c.rigidDynTherm[rigidBindIdx].len: return
  c.rigidDynTherm[rigidBindIdx][sampleIdx] = DynThermalSample[T](
    active: true, conductivity: conductivity, robinH: robinH, imposedFlux: imposedFlux,
    localNormal: localNormal, hasNormal: lengthSq(localNormal) > T(1e-20))
  c.hasDynHetThermal = true

proc setSoftBoundaryThermalSample*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; softBindIdx, sampleIdx: int;
  conductivity, robinH, imposedFlux: T
) =
  ## Slice 24: sets per-sample heterogeneous thermal properties on a soft-body boundary sample
  ## (the live deformed triangle unit normal is used automatically).
  if softBindIdx < 0 or sampleIdx < 0 or softBindIdx >= c.softBinds.len: return
  if c.softDynTherm.len < c.softBinds.len: c.softDynTherm.setLen(c.softBinds.len)
  if c.softDynTherm[softBindIdx].len < c.softBinds[softBindIdx].triVerts.len:
    c.softDynTherm[softBindIdx].setLen(c.softBinds[softBindIdx].triVerts.len)
  if sampleIdx >= c.softDynTherm[softBindIdx].len: return
  c.softDynTherm[softBindIdx][sampleIdx] = DynThermalSample[T](
    active: true, conductivity: conductivity, robinH: robinH, imposedFlux: imposedFlux,
    hasNormal: true)
  c.hasDynHetThermal = true

proc setArtLinkBoundaryThermalSample*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; artBindIdx, linkIdx, sampleIdx: int;
  conductivity, robinH, imposedFlux: T; localNormal: Vec3[T] = zeroVec3[T]()
) =
  ## Slice 24: sets per-sample heterogeneous dynamic thermal properties on an articulation link boundary sample.
  if artBindIdx < 0 or linkIdx < 0 or sampleIdx < 0 or artBindIdx >= c.artBinds.len: return
  if linkIdx >= c.artBinds[artBindIdx].links.len: return
  if c.artDynTherm.len < c.artBinds.len: c.artDynTherm.setLen(c.artBinds.len)
  if c.artDynTherm[artBindIdx].len < c.artBinds[artBindIdx].links.len:
    c.artDynTherm[artBindIdx].setLen(c.artBinds[artBindIdx].links.len)
  if c.artDynTherm[artBindIdx][linkIdx].len < c.artBinds[artBindIdx].links[linkIdx].localPts.len:
    c.artDynTherm[artBindIdx][linkIdx].setLen(c.artBinds[artBindIdx].links[linkIdx].localPts.len)
  if sampleIdx >= c.artDynTherm[artBindIdx][linkIdx].len: return
  c.artDynTherm[artBindIdx][linkIdx][sampleIdx] = DynThermalSample[T](
    active: true, conductivity: conductivity, robinH: robinH, imposedFlux: imposedFlux,
    localNormal: localNormal, hasNormal: lengthSq(localNormal) > T(1e-20))
  c.hasDynHetThermal = true

# --- Unified Pass A (Read-Only Parallel Worker — CSR Fallback, Single & Multiphase) ---
type
  UnifiedPassACtx[T: SomeFloat] = object
    n: int
    m, invM, rho0, invRho0, vol0, wSelf, alphaTilde, relaxEps: T
    isMultiphase, useThermExp: bool
    thermVol0: ptr UncheckedArray[T]
    kernel: FluidKernel[T]
    pred: ptr UncheckedArray[Vec3[T]]
    lam, dLam, rho: ptr UncheckedArray[T]
    pInvMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbPsi: ptr UncheckedArray[T]
    dbKind: ptr UncheckedArray[uint8]
    dbOwnerIdx, dbSubIdx: ptr UncheckedArray[int32]
    rViews: ptr UncheckedArray[MpRigidView[T]]
    sViews: ptr UncheckedArray[MpSoftView[T]]
    aViews: ptr UncheckedArray[MpArtView[T]]

proc unifiedPassAWorker[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.gcsafe.} =
  let ctx = cast[ptr UnifiedPassACtx[T]](ctxPtr)
  let h2 = ctx.kernel.h2
  for i in startIdx ..< endIdx:
    let xi = ctx.pred[i]
    let v0i = if ctx.useThermExp: ctx.thermVol0[i] else: ctx.vol0
    var phi = v0i * ctx.wSelf
    var gradSelf = zeroVec3[T]()
    var sumWJ = T(0)

    let fs = ctx.ffOff[i]; let fe = ctx.ffOff[i + 1]
    for e in fs ..< fe:
      let j = ctx.ffIdx[e]
      let diff = xi - ctx.pred[j]
      let r2 = lengthSq(diff)
      if r2 < h2:
        let r = sqrt(r2)
        let v0j = if ctx.useThermExp: ctx.thermVol0[j] else: ctx.vol0
        phi += v0j * evalW(ctx.kernel, r)
        let g = evalGradW(ctx.kernel, diff, r) * v0j
        gradSelf = gradSelf + g
        let wj = if ctx.isMultiphase: ctx.pInvMass[j] else: ctx.invM
        sumWJ += wj * lengthSq(g)

    let ss = ctx.sbOff[i]; let se = ctx.sbOff[i + 1]
    for e in ss ..< se:
      let b = ctx.sbIdx[e]
      let diff = xi - ctx.sbPos[b]
      let r2 = lengthSq(diff)
      if r2 < h2:
        let r = sqrt(r2)
        let vb = ctx.sbPsi[b] * ctx.invRho0
        phi += vb * evalW(ctx.kernel, r)
        let g = evalGradW(ctx.kernel, diff, r) * vb
        gradSelf = gradSelf + g

    # Dynamic boundaries across ALL 3 solid paradigms
    var rIds: array[MaxLocalRigid, int32]
    var rG: array[MaxLocalRigid, Vec3[T]]
    var rTau: array[MaxLocalRigid, Vec3[T]]
    var rCnt = 0

    var sOwner: array[MaxLocalSoftV, int32]
    var sVert: array[MaxLocalSoftV, int32]
    var sG: array[MaxLocalSoftV, Vec3[T]]
    var sCnt = 0

    var aOwner: array[MaxLocalArtL, int32]
    var aLink: array[MaxLocalArtL, int32]
    var aF: array[MaxLocalArtL, SpatialVec[T]]
    var aCnt = 0

    let ds = ctx.dbOff[i]; let de = ctx.dbOff[i + 1]
    for e in ds ..< de:
      let b = ctx.dbIdx[e]
      let xb = ctx.dbPos[b]
      let diff = xi - xb
      let r2 = lengthSq(diff)
      if r2 < h2:
        let r = sqrt(r2)
        let vb = ctx.dbPsi[b] * ctx.invRho0
        phi += vb * evalW(ctx.kernel, r)
        let g = evalGradW(ctx.kernel, diff, r) * vb
        gradSelf = gradSelf + g
        let kind = ctx.dbKind[b]
        let own = ctx.dbOwnerIdx[b]
        let sub = ctx.dbSubIdx[b]
        if kind == MpKindRigid:
          let rv = ctx.rViews[own]
          if rv.isDyn:
            let tau = cross(xb - rv.pos, g)
            var found = -1
            for k in 0 ..< rCnt:
              if rIds[k] == own: found = k; break
            if found >= 0:
              rG[found] = rG[found] + g
              rTau[found] = rTau[found] + tau
            elif rCnt < MaxLocalRigid:
              rIds[rCnt] = own; rG[rCnt] = g; rTau[rCnt] = tau; inc rCnt
        elif kind == MpKindSoft:
          let sv = ctx.sViews[own]
          let tv = sv.triVerts[sub]
          let bw = sv.baryWeights[sub]
          for c in 0 ..< 3:
            let vIdx = tv[c]
            let wv = sv.invMass[vIdx]
            if wv > T(0) and bw[c] > T(0):
              let gv = g * bw[c]
              var found = -1
              for k in 0 ..< sCnt:
                if sOwner[k] == own and sVert[k] == vIdx: found = k; break
              if found >= 0:
                sG[found] = sG[found] + gv
              elif sCnt < MaxLocalSoftV:
                sOwner[sCnt] = own; sVert[sCnt] = vIdx; sG[sCnt] = gv; inc sCnt
        else:
          let av = ctx.aViews[own]
          let fL = worldPointWrenchInLink(av.xWorld[sub], xb, g)
          var found = -1
          for k in 0 ..< aCnt:
            if aOwner[k] == own and aLink[k] == sub: found = k; break
          if found >= 0:
            aF[found] = aF[found] + fL
          elif aCnt < MaxLocalArtL:
            aOwner[aCnt] = own; aLink[aCnt] = sub; aF[aCnt] = fL; inc aCnt

    let rho0i = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].restDensity else: ctx.rho0
    ctx.rho[i] = phi * rho0i
    let cVal = phi - T(1)
    if cVal <= T(0):
      ctx.dLam[i] = T(0)
      continue

    let wi = if ctx.isMultiphase: ctx.pInvMass[i] else: ctx.invM
    var sTot = wi * lengthSq(gradSelf) + sumWJ
    for k in 0 ..< rCnt:
      let rv = ctx.rViews[rIds[k]]
      sTot += rv.invMass * lengthSq(rG[k]) + dot(rTau[k], rv.invInertiaWorld * rTau[k])
    for k in 0 ..< sCnt:
      let sv = ctx.sViews[sOwner[k]]
      sTot += sv.invMass[sVert[k]] * lengthSq(sG[k])
    for k in 0 ..< aCnt:
      let av = ctx.aViews[aOwner[k]]
      let lK = aLink[k]
      if av.useCrossLinks and av.nLinks <= 16:
        for mIdx in 0 ..< aCnt:
          if aOwner[mIdx] == aOwner[k]:
            let lM = aLink[mIdx]
            let kLM = av.kFull[lK * av.nLinks + lM]
            sTot += dot(aF[k], mat6MulSpatial(kLM, aF[mIdx]))
      else:
        sTot += quadFormMat6(av.kDiag[lK], aF[k])

    let dl = -(cVal + ctx.alphaTilde * ctx.lam[i]) / (sTot + ctx.alphaTilde + ctx.relaxEps)
    ctx.dLam[i] = dl
    ctx.lam[i] = ctx.lam[i] + dl

type
  UnifiedPassBCtx[T: SomeFloat] = object
    n: int
    m, invM, invRho0, vol0, omega: T
    isMultiphase, useThermExp: bool
    thermVol0: ptr UncheckedArray[T]
    kernel: FluidKernel[T]
    pred, dx: ptr UncheckedArray[Vec3[T]]
    dLam: ptr UncheckedArray[T]
    pInvMass: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbPsi: ptr UncheckedArray[T]

proc unifiedPassBWorker[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.gcsafe.} =
  let ctx = cast[ptr UnifiedPassBCtx[T]](ctxPtr)
  let h2 = ctx.kernel.h2
  for i in startIdx ..< endIdx:
    let xi = ctx.pred[i]
    let dli = ctx.dLam[i]
    var dp = zeroVec3[T]()
    let v0i = if ctx.useThermExp: ctx.thermVol0[i] else: ctx.vol0
    let fs = ctx.ffOff[i]; let fe = ctx.ffOff[i + 1]
    for e in fs ..< fe:
      let j = ctx.ffIdx[e]
      let symW =
        if ctx.useThermExp: dli * ctx.thermVol0[j] + ctx.dLam[j] * v0i
        else: (dli + ctx.dLam[j]) * ctx.vol0
      if symW != T(0):
        let diff = xi - ctx.pred[j]
        let r2 = lengthSq(diff)
        if r2 < h2:
          let g = evalGradW(ctx.kernel, diff, sqrt(r2)) * symW
          dp = dp + g
    if dli != T(0):
      let ss = ctx.sbOff[i]; let se = ctx.sbOff[i + 1]
      for e in ss ..< se:
        let b = ctx.sbIdx[e]
        let diff = xi - ctx.sbPos[b]
        let r2 = lengthSq(diff)
        if r2 < h2:
          let g = evalGradW(ctx.kernel, diff, sqrt(r2)) * (ctx.sbPsi[b] * ctx.invRho0)
          dp = dp + g * dli
      let ds = ctx.dbOff[i]; let de = ctx.dbOff[i + 1]
      for e in ds ..< de:
        let b = ctx.dbIdx[e]
        let diff = xi - ctx.dbPos[b]
        let r2 = lengthSq(diff)
        if r2 < h2:
          let g = evalGradW(ctx.kernel, diff, sqrt(r2)) * (ctx.dbPsi[b] * ctx.invRho0)
          dp = dp + g * dli
    let wi = if ctx.isMultiphase: ctx.pInvMass[i] else: ctx.invM
    ctx.dx[i] = dp * (ctx.omega * wi)

# --- Unified ContigSlab + Simd4 Pass A/B Workers (Slice 18, Single & Multiphase) ---

func hsum4Mp[T: SomeFloat](v: Float4[T]): T {.inline.} =
  let a = unpack4(v)
  ((a[0] + a[1]) + (a[2] + a[3]))

type
  UnifiedSlabCtx[T: SomeFloat] = object
    n: int
    invM, rho0, invRho0, vol0, wSelf, omega, alphaTilde, relaxEps: T
    invH, h2, cW, cGradW: T
    isMultiphase, useThermExp: bool
    thermVol0: ptr UncheckedArray[T]
    px, py, pz: ptr UncheckedArray[T]
    dpx, dpy, dpz: ptr UncheckedArray[T]
    lam, dLam, rho: ptr UncheckedArray[T]
    pInvMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    ffMax, sbMax, dbMax: int32
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    dbCnt, dbSlab, dbOvOff, dbOvIdx: ptr UncheckedArray[int32]
    ffHasOv, sbHasOv, dbHasOv, hasStatic, hasDyn: bool
    sbPx, sbPy, sbPz, sbPsi: ptr UncheckedArray[T]
    dbPx, dbPy, dbPz, dbPsi: ptr UncheckedArray[T]
    dbKind: ptr UncheckedArray[uint8]
    dbOwnerIdx, dbSubIdx: ptr UncheckedArray[int32]
    rViews: ptr UncheckedArray[MpRigidView[T]]
    sViews: ptr UncheckedArray[MpSoftView[T]]
    aViews: ptr UncheckedArray[MpArtView[T]]

proc unifiedSlabPassAWorker[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr UnifiedSlabCtx[T]](ctxPtr)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let four4 = splat4(T(4))
  let invH4 = splat4(c.invH)
  let cW4 = splat4(c.cW)
  let cG4 = splat4(c.cGradW)
  let vol04 = splat4(c.vol0)
  let invRho04 = splat4(c.invRho0)
  let invM4 = splat4(c.invM)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    var phiA = splat4(T(0))
    var gxA = splat4(T(0)); var gyA = splat4(T(0)); var gzA = splat4(T(0))
    var sJA = splat4(T(0))

    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    var k = 0
    while k + 4 <= fCnt:
      let j0 = c.ffSlab[fBase + k]
      let j1 = c.ffSlab[fBase + k + 1]
      let j2 = c.ffSlab[fBase + k + 2]
      let j3 = c.ffSlab[fBase + k + 3]
      let rx = pxv - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let ry = pyv - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let rz = pzv - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let q = r * invH4
      let d = max4(zero4, one4 - q)
      let d2 = d * d
      let v0j4 =
        if c.useThermExp: set4(c.thermVol0[j0], c.thermVol0[j1], c.thermVol0[j2], c.thermVol0[j3])
        else: vol04
      phiA = phiA + cW4 * (d2 * d2) * (one4 + four4 * q) * v0j4
      let gs = cG4 * (d2 * d) * v0j4
      let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
      gxA = gxA + gx; gyA = gyA + gy; gzA = gzA + gz
      let wj = if c.isMultiphase: set4(c.pInvMass[j0], c.pInvMass[j1], c.pInvMass[j2], c.pInvMass[j3]) else: invM4
      sJA = sJA + wj * (gx * gx + gy * gy + gz * gz)
      k += 4

    let v0iSelf = if c.useThermExp: c.thermVol0[i] else: c.vol0
    var phi = v0iSelf * c.wSelf + hsum4Mp(phiA)
    var gxS = hsum4Mp(gxA); var gyS = hsum4Mp(gyA); var gzS = hsum4Mp(gzA)
    var sumWJ = hsum4Mp(sJA)

    template accumF(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let r = sqrt(r2); let q = r * c.invH; let d = T(1) - q; let d2 = d * d
        let v0j = if c.useThermExp: c.thermVol0[jIdx] else: c.vol0
        phi += v0j * c.cW * (d2 * d2) * (T(1) + T(4) * q)
        let gs = c.cGradW * (d2 * d) * v0j
        let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
        gxS += gx; gyS += gy; gzS += gz
        let wj = if c.isMultiphase: c.pInvMass[jIdx] else: c.invM
        sumWJ += wj * (gx * gx + gy * gy + gz * gz)

    while k < fCnt: accumF(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumF(c.ffOvIdx[e])

    if c.hasStatic:
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var sk = 0
      var sPhi = splat4(T(0))
      var sgx = splat4(T(0)); var sgy = splat4(T(0)); var sgz = splat4(T(0))
      while sk + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + sk]
        let b1 = c.sbSlab[sBase + sk + 1]
        let b2 = c.sbSlab[sBase + sk + 2]
        let b3 = c.sbSlab[sBase + sk + 3]
        let rx = pxv - set4(c.sbPx[b0], c.sbPx[b1], c.sbPx[b2], c.sbPx[b3])
        let ry = pyv - set4(c.sbPy[b0], c.sbPy[b1], c.sbPy[b2], c.sbPy[b3])
        let rz = pzv - set4(c.sbPz[b0], c.sbPz[b1], c.sbPz[b2], c.sbPz[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let q = r * invH4
        let d = max4(zero4, one4 - q)
        let d2 = d * d
        let vb = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3]) * invRho04
        sPhi = sPhi + cW4 * (d2 * d2) * (one4 + four4 * q) * vb
        let gs = cG4 * (d2 * d) * vb
        sgx = sgx + rx * gs; sgy = sgy + ry * gs; sgz = sgz + rz * gs
        sk += 4
      phi += hsum4Mp(sPhi)
      gxS += hsum4Mp(sgx); gyS += hsum4Mp(sgy); gzS += hsum4Mp(sgz)
      template accumSb(bIdx: int32) =
        let rx = pxi - c.sbPx[bIdx]; let ry = pyi - c.sbPy[bIdx]; let rz = pzi - c.sbPz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let r = sqrt(r2); let q = r * c.invH; let d = T(1) - q; let d2 = d * d
          let vb = c.sbPsi[bIdx] * c.invRho0
          phi += vb * c.cW * (d2 * d2) * (T(1) + T(4) * q)
          let gs = c.cGradW * (d2 * d) * vb
          gxS += rx * gs; gyS += ry * gs; gzS += rz * gs
      while sk < sCnt: accumSb(c.sbSlab[sBase + sk]); inc sk
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): accumSb(c.sbOvIdx[e])

    # Dynamic boundaries across ALL 3 solid paradigms
    var rIds: array[MaxLocalRigid, int32]
    var rG: array[MaxLocalRigid, Vec3[T]]
    var rTau: array[MaxLocalRigid, Vec3[T]]
    var rCnt = 0

    var sOwner: array[MaxLocalSoftV, int32]
    var sVert: array[MaxLocalSoftV, int32]
    var sG: array[MaxLocalSoftV, Vec3[T]]
    var sCnt = 0

    var aOwner: array[MaxLocalArtL, int32]
    var aLink: array[MaxLocalArtL, int32]
    var aF: array[MaxLocalArtL, SpatialVec[T]]
    var aCnt = 0

    if c.hasDyn:
      template accumDb(bIdx: int32) =
        let xbx = c.dbPx[bIdx]; let xby = c.dbPy[bIdx]; let xbz = c.dbPz[bIdx]
        let rx = pxi - xbx; let ry = pyi - xby; let rz = pzi - xbz
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let r = sqrt(r2); let q = r * c.invH; let d = T(1) - q; let d2 = d * d
          let vb = c.dbPsi[bIdx] * c.invRho0
          phi += vb * c.cW * (d2 * d2) * (T(1) + T(4) * q)
          let gs = c.cGradW * (d2 * d) * vb
          let g = vec3(rx * gs, ry * gs, rz * gs)
          gxS += g.x; gyS += g.y; gzS += g.z
          let kind = c.dbKind[bIdx]
          let own = c.dbOwnerIdx[bIdx]
          let sub = c.dbSubIdx[bIdx]
          let xb = vec3(xbx, xby, xbz)
          if kind == MpKindRigid:
            let rv = c.rViews[own]
            if rv.isDyn:
              let tau = cross(xb - rv.pos, g)
              var found = -1
              for kk in 0 ..< rCnt:
                if rIds[kk] == own: found = kk; break
              if found >= 0:
                rG[found] = rG[found] + g
                rTau[found] = rTau[found] + tau
              elif rCnt < MaxLocalRigid:
                rIds[rCnt] = own; rG[rCnt] = g; rTau[rCnt] = tau; inc rCnt
          elif kind == MpKindSoft:
            let sv = c.sViews[own]
            let tv = sv.triVerts[sub]
            let bw = sv.baryWeights[sub]
            for cc in 0 ..< 3:
              let vIdx = tv[cc]
              let wv = sv.invMass[vIdx]
              if wv > T(0) and bw[cc] > T(0):
                let gv = g * bw[cc]
                var found = -1
                for kk in 0 ..< sCnt:
                  if sOwner[kk] == own and sVert[kk] == vIdx: found = kk; break
                if found >= 0:
                  sG[found] = sG[found] + gv
                elif sCnt < MaxLocalSoftV:
                  sOwner[sCnt] = own; sVert[sCnt] = vIdx; sG[sCnt] = gv; inc sCnt
          else:
            let av = c.aViews[own]
            let fL = worldPointWrenchInLink(av.xWorld[sub], xb, g)
            var found = -1
            for kk in 0 ..< aCnt:
              if aOwner[kk] == own and aLink[kk] == sub: found = kk; break
            if found >= 0:
              aF[found] = aF[found] + fL
            elif aCnt < MaxLocalArtL:
              aOwner[aCnt] = own; aLink[aCnt] = sub; aF[aCnt] = fL; inc aCnt

      let dCnt = int(c.dbCnt[i])
      let dBase = i * int(c.dbMax)
      for dk in 0 ..< dCnt: accumDb(c.dbSlab[dBase + dk])
      if c.dbHasOv:
        for e in int(c.dbOvOff[i]) ..< int(c.dbOvOff[i + 1]): accumDb(c.dbOvIdx[e])

    let rho0i = if c.isMultiphase: c.phases[int(c.phaseId[i])].restDensity else: c.rho0
    c.rho[i] = phi * rho0i
    let cVal = phi - T(1)
    if cVal <= T(0):
      c.dLam[i] = T(0)
      continue

    let wi = if c.isMultiphase: c.pInvMass[i] else: c.invM
    var sTot = wi * (gxS * gxS + gyS * gyS + gzS * gzS) + sumWJ
    for kk in 0 ..< rCnt:
      let rv = c.rViews[rIds[kk]]
      sTot += rv.invMass * lengthSq(rG[kk]) + dot(rTau[kk], rv.invInertiaWorld * rTau[kk])
    for kk in 0 ..< sCnt:
      let sv = c.sViews[sOwner[kk]]
      sTot += sv.invMass[sVert[kk]] * lengthSq(sG[kk])
    for kk in 0 ..< aCnt:
      let av = c.aViews[aOwner[kk]]
      let lK = aLink[kk]
      if av.useCrossLinks and av.nLinks <= 16:
        for mIdx in 0 ..< aCnt:
          if aOwner[mIdx] == aOwner[kk]:
            let lM = aLink[mIdx]
            let kLM = av.kFull[lK * av.nLinks + lM]
            sTot += dot(aF[kk], mat6MulSpatial(kLM, aF[mIdx]))
      else:
        sTot += quadFormMat6(av.kDiag[lK], aF[kk])

    let dl = -(cVal + c.alphaTilde * c.lam[i]) / (sTot + c.alphaTilde + c.relaxEps)
    c.dLam[i] = dl
    c.lam[i] = c.lam[i] + dl

proc unifiedSlabPassBWorker[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr UnifiedSlabCtx[T]](ctxPtr)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let invH4 = splat4(c.invH)
  let cG4 = splat4(c.cGradW)
  let vol04 = splat4(c.vol0)
  let invRho04 = splat4(c.invRho0)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let dli = c.dLam[i]
    let dli4 = splat4(dli)
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    var dxA = splat4(T(0)); var dyA = splat4(T(0)); var dzA = splat4(T(0))

    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    var k = 0
    while k + 4 <= fCnt:
      let j0 = c.ffSlab[fBase + k]
      let j1 = c.ffSlab[fBase + k + 1]
      let j2 = c.ffSlab[fBase + k + 2]
      let j3 = c.ffSlab[fBase + k + 3]
      let symW4 =
        if c.useThermExp:
          dli4 * set4(c.thermVol0[j0], c.thermVol0[j1], c.thermVol0[j2], c.thermVol0[j3]) +
          set4(c.dLam[j0], c.dLam[j1], c.dLam[j2], c.dLam[j3]) * splat4(c.thermVol0[i])
        else:
          vol04 * (dli4 + set4(c.dLam[j0], c.dLam[j1], c.dLam[j2], c.dLam[j3]))
      let rx = pxv - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let ry = pyv - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let rz = pzv - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let d = max4(zero4, one4 - r * invH4)
      let gs = cG4 * (d * d * d) * symW4
      dxA = dxA + rx * gs; dyA = dyA + ry * gs; dzA = dzA + rz * gs
      k += 4

    var dx = hsum4Mp(dxA); var dy = hsum4Mp(dyA); var dz = hsum4Mp(dzA)
    let v0iB = if c.useThermExp: c.thermVol0[i] else: c.vol0
    template accumFB(jIdx: int32) =
      let symW =
        if c.useThermExp: dli * c.thermVol0[jIdx] + c.dLam[jIdx] * v0iB
        else: c.vol0 * (dli + c.dLam[jIdx])
      if symW != T(0):
        let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let gs = c.cGradW * (d * d * d) * symW
          dx += rx * gs; dy += ry * gs; dz += rz * gs
    while k < fCnt: accumFB(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumFB(c.ffOvIdx[e])

    if dli != T(0) and c.hasStatic:
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var sk = 0
      var sdx = splat4(T(0)); var sdy = splat4(T(0)); var sdz = splat4(T(0))
      while sk + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + sk]
        let b1 = c.sbSlab[sBase + sk + 1]
        let b2 = c.sbSlab[sBase + sk + 2]
        let b3 = c.sbSlab[sBase + sk + 3]
        let rx = pxv - set4(c.sbPx[b0], c.sbPx[b1], c.sbPx[b2], c.sbPx[b3])
        let ry = pyv - set4(c.sbPy[b0], c.sbPy[b1], c.sbPy[b2], c.sbPy[b3])
        let rz = pzv - set4(c.sbPz[b0], c.sbPz[b1], c.sbPz[b2], c.sbPz[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let d = max4(zero4, one4 - r * invH4)
        let vb = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3]) * invRho04
        let gs = cG4 * (d * d * d) * vb * dli4
        sdx = sdx + rx * gs; sdy = sdy + ry * gs; sdz = sdz + rz * gs
        sk += 4
      dx += hsum4Mp(sdx); dy += hsum4Mp(sdy); dz += hsum4Mp(sdz)
      template accumSB(bIdx: int32) =
        let rx = pxi - c.sbPx[bIdx]; let ry = pyi - c.sbPy[bIdx]; let rz = pzi - c.sbPz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let gs = c.cGradW * (d * d * d) * (c.sbPsi[bIdx] * c.invRho0) * dli
          dx += rx * gs; dy += ry * gs; dz += rz * gs
      while sk < sCnt: accumSB(c.sbSlab[sBase + sk]); inc sk
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): accumSB(c.sbOvIdx[e])

    if dli != T(0) and c.hasDyn:
      let dCnt = int(c.dbCnt[i])
      let dBase = i * int(c.dbMax)
      var dk = 0
      var ddx = splat4(T(0)); var ddy = splat4(T(0)); var ddz = splat4(T(0))
      while dk + 4 <= dCnt:
        let b0 = c.dbSlab[dBase + dk]
        let b1 = c.dbSlab[dBase + dk + 1]
        let b2 = c.dbSlab[dBase + dk + 2]
        let b3 = c.dbSlab[dBase + dk + 3]
        let rx = pxv - set4(c.dbPx[b0], c.dbPx[b1], c.dbPx[b2], c.dbPx[b3])
        let ry = pyv - set4(c.dbPy[b0], c.dbPy[b1], c.dbPy[b2], c.dbPy[b3])
        let rz = pzv - set4(c.dbPz[b0], c.dbPz[b1], c.dbPz[b2], c.dbPz[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let d = max4(zero4, one4 - r * invH4)
        let vb = set4(c.dbPsi[b0], c.dbPsi[b1], c.dbPsi[b2], c.dbPsi[b3]) * invRho04
        let gs = cG4 * (d * d * d) * vb * dli4
        ddx = ddx + rx * gs; ddy = ddy + ry * gs; ddz = ddz + rz * gs
        dk += 4
      dx += hsum4Mp(ddx); dy += hsum4Mp(ddy); dz += hsum4Mp(ddz)
      template accumDB(bIdx: int32) =
        let rx = pxi - c.dbPx[bIdx]; let ry = pyi - c.dbPy[bIdx]; let rz = pzi - c.dbPz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let gs = c.cGradW * (d * d * d) * (c.dbPsi[bIdx] * c.invRho0) * dli
          dx += rx * gs; dy += ry * gs; dz += rz * gs
      while dk < dCnt: accumDB(c.dbSlab[dBase + dk]); inc dk
      if c.dbHasOv:
        for e in int(c.dbOvOff[i]) ..< int(c.dbOvOff[i + 1]): accumDB(c.dbOvIdx[e])

    let wi = if c.isMultiphase: c.pInvMass[i] else: c.invM
    let fac = c.omega * wi
    c.dpx[i] = dx * fac; c.dpy[i] = dy * fac; c.dpz[i] = dz * fac

# --- Surface Normal & Surface Tension Parallel Workers (CSR & ContigSlab aware) ---
type
  SurfNormCtx[T: SomeFloat] = object
    m, invRho0: T
    isMultiphase, useSlab, ffHasOv: bool
    ffMax: int32
    kernel: FluidKernel[T]
    pos: ptr UncheckedArray[Vec3[T]]
    rho, pMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    normals: ptr UncheckedArray[Vec3[T]]

proc surfNormWorker[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.gcsafe.} =
  let ctx = cast[ptr SurfNormCtx[T]](ctxPtr)
  let h = ctx.kernel.h; let h2 = ctx.kernel.h2
  for i in startIdx ..< endIdx:
    let xi = ctx.pos[i]
    var ni = zeroVec3[T]()
    template accumSN(jIdx: int32) =
      let diff = xi - ctx.pos[jIdx]
      let r2 = lengthSq(diff)
      if r2 < h2:
        let mj = if ctx.isMultiphase: ctx.pMass[jIdx] else: ctx.m
        let rho0j = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[jIdx])].restDensity else: T(1) / ctx.invRho0
        let rhoj = max(ctx.rho[jIdx], T(0.25) * rho0j)
        ni = ni + evalGradW(ctx.kernel, diff, sqrt(r2)) * (mj / rhoj)
    if ctx.useSlab:
      let fCnt = int(ctx.ffCnt[i])
      let fBase = i * int(ctx.ffMax)
      for k in 0 ..< fCnt: accumSN(ctx.ffSlab[fBase + k])
      if ctx.ffHasOv:
        for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accumSN(ctx.ffOvIdx[e])
    else:
      let fs = ctx.ffOff[i]; let fe = ctx.ffOff[i + 1]
      for e in fs ..< fe: accumSN(ctx.ffIdx[e])
    ctx.normals[i] = ni * h

type
  SurfTensionCtx[T: SomeFloat] = object
    m, rho0, gamma, dt: T
    useCurv, isMultiphase, useSlab, ffHasOv: bool
    ffMax: int32
    kernel: FluidKernel[T]
    pos: ptr UncheckedArray[Vec3[T]]
    rho, pMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    normals: ptr UncheckedArray[Vec3[T]]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    dvOut: ptr UncheckedArray[Vec3[T]]

proc surfTensionWorker[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.gcsafe.} =
  let ctx = cast[ptr SurfTensionCtx[T]](ctxPtr)
  let h = ctx.kernel.h; let h2 = ctx.kernel.h2
  for i in startIdx ..< endIdx:
    let xi = ctx.pos[i]
    let rho0i = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].restDensity else: ctx.rho0
    let rhoi = max(ctx.rho[i], T(0.25) * rho0i)
    let ni = ctx.normals[i]
    var acc = zeroVec3[T]()
    template accumST(jIdx: int32) =
      let diff = xi - ctx.pos[jIdx]
      let r2 = lengthSq(diff)
      if r2 < h2 and r2 > T(1e-24):
        let r = sqrt(r2)
        let mj = if ctx.isMultiphase: ctx.pMass[jIdx] else: ctx.m
        let rho0j = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[jIdx])].restDensity else: ctx.rho0
        let rhoj = max(ctx.rho[jIdx], T(0.25) * rho0j)
        let kFac = (rho0i + rho0j) / (rhoi + rhoj)
        let cVal = evalCohesionC(r, h)
        let fCoh = diff * (-ctx.gamma * mj * cVal / r)
        var fTot = fCoh
        if ctx.useCurv:
          let fCurv = (ni - ctx.normals[jIdx]) * (-ctx.gamma)
          fTot = fTot + fCurv
        acc = acc + fTot * kFac
    if ctx.useSlab:
      let fCnt = int(ctx.ffCnt[i])
      let fBase = i * int(ctx.ffMax)
      for k in 0 ..< fCnt: accumST(ctx.ffSlab[fBase + k])
      if ctx.ffHasOv:
        for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accumST(ctx.ffOvIdx[e])
    else:
      let fs = ctx.ffOff[i]; let fe = ctx.ffOff[i + 1]
      for e in fs ..< fe: accumST(ctx.ffIdx[e])
    ctx.dvOut[i] = acc * ctx.dt

# --- Shared Featherstone K_L Precomputation Helper (Trap 7) ---
proc ensureArtKReady[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  arts: var openArray[Articulation[T]];
  reuseFresh: bool;
) =
  let na = arts.len
  if c.artKDiag.len < na: c.artKDiag.setLen(na)
  if c.artKFull.len < na: c.artKFull.setLen(na)
  if c.artDvBuf.len < na: c.artDvBuf.setLen(na)
  if c.artDdqBuf.len < na: c.artDdqBuf.setLen(na)
  if c.artKFresh.len < na: c.artKFresh.setLen(na)
  for aIdx in 0 ..< na:
    let nL = arts[aIdx].links.len
    if c.artKDiag[aIdx].len != nL: c.artKDiag[aIdx].setLen(nL)
    if c.artKFull[aIdx].len != nL * nL: c.artKFull[aIdx].setLen(nL * nL)
    if c.artDvBuf[aIdx].len != nL: c.artDvBuf[aIdx].setLen(nL)
    if c.artDdqBuf[aIdx].len != arts[aIdx].nV: c.artDdqBuf[aIdx].setLen(arts[aIdx].nV)
    if (not reuseFresh) or (not c.artKFresh[aIdx]):
      var tmpBaseAcc: SpatialVec[T]
      arts[aIdx].computeAba(zeroVec3[T](), tmpBaseAcc, c.artDdqBuf[aIdx])
      arts[aIdx].precomputeSpatialInvInertia(
        c.artKDiag[aIdx], c.artKFull[aIdx], c.artDvBuf[aIdx],
        computeCrossLinks = false,
      )
      c.artKFresh[aIdx] = true

# --- Direct Rigid-Articulation Narrowphase Contact (AABB + Persistent Warm-Start + Featherstone K_L + PGS) ---
proc resolveRigidArtContacts*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  w: var PhysicsWorld[T];
  arts: var openArray[Articulation[T]];
  subDt: T;
  reuseArtK: bool = false;
) =
  c.raContacts.setLen(0)
  c.raWarmCurr.setLen(0)
  c.raWarmHits = 0
  let wsEnabled = c.cfg.enableRigidArtWarmStart and c.cfg.rigidArtWarmStartScale > T(0)
  let wsScale = c.cfg.rigidArtWarmStartScale
  let restThresh = c.cfg.rigidArtRestitutionThresh
  let matchRadSq = T(0.02) * T(0.02)

  for aIdx in 0 ..< arts.len:
    arts[aIdx].forwardKinematics()
    let nL = arts[aIdx].links.len
    for lIdx in 0 ..< nL:
      template link(): untyped = arts[aIdx].links[lIdx]
      if not link.hasCollider: continue
      let xW = arts[aIdx].xWorld[lIdx]
      let linkXf = transform(arts[aIdx].qWorld[lIdx], xW.r) * link.colliderOffset
      let linkAabb = computeAabb(link.shape, linkXf)
      for rBindIdx in 0 ..< c.rigidBinds.len:
        let dIdx = w.arena.denseIndex(c.rigidBinds[rBindIdx].handle)
        if dIdx < 0: continue
        template sim(): untyped = w.arena.sims[dIdx]
        let rXf = transform(sim.rot, sim.pos)
        let rAabb = computeAabb(sim.shape, rXf)
        if not overlaps(linkAabb, rAabb): continue
        let mf = collideShapes(sim.shape, rXf, link.shape, linkXf)
        if mf.count > 0:
          let rest = max(sim.restitution, link.restitution)
          var fric = sqrt(max(T(0), sim.friction * link.friction))
          block:
            let hasR = rBindIdx < c.rigidThermal.len and c.rigidThermal[rBindIdx].enabled
            let hasA = aIdx < c.artLinkThermal.len and lIdx < c.artLinkThermal[aIdx].len and c.artLinkThermal[aIdx][lIdx].enabled
            if (hasR and c.rigidThermal[rBindIdx].frictionModel.kind != tfmNone) or
               (hasA and c.artLinkThermal[aIdx][lIdx].frictionModel.kind != tfmNone):
              let stR = if hasR: c.rigidThermal[rBindIdx] else: defaultSolidThermal[T]()
              let stA = if hasA: c.artLinkThermal[aIdx][lIdx] else: defaultSolidThermal[T]()
              let eR = if stR.thermalEffusivity > T(0): stR.thermalEffusivity
                       elif stR.conductivity > T(0) and stR.volumetricHeatCapacity > T(0): sqrt(stR.conductivity * stR.volumetricHeatCapacity)
                       else: T(0)
              let eA = if stA.thermalEffusivity > T(0): stA.thermalEffusivity
                       elif stA.conductivity > T(0) and stA.volumetricHeatCapacity > T(0): sqrt(stA.conductivity * stA.volumetricHeatCapacity)
                       else: T(0)
              fric = combineThermalFriction(
                stR.frictionModel, sim.friction, stR.temp, eR, stR.conductivity,
                stA.frictionModel, link.friction, stA.temp, eA, stA.conductivity,
              )
          let invRotR = inverse(sim.rot)
          for pIdx in 0 ..< mf.count:
            let pt = (mf.points[pIdx].worldA + mf.points[pIdx].worldB) * T(0.5)
            let nOnR = -mf.normal
            let (t1, t2) = duffOnb(nOnR)
            let vArt0 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], pt)
            let vRig0 = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, pt - sim.pos)
            let vn0 = dot(vRig0 - vArt0, nOnR)
            let penVal = mf.points[pIdx].penetration
            let isBounce = vn0 < -restThresh
            let tVn =
              if isBounce: -rest * vn0
              elif penVal > c.cfg.rigidArtSlop and c.cfg.rigidArtBaumgarte > T(0):
                (c.cfg.rigidArtBaumgarte / subDt) * (penVal - c.cfg.rigidArtSlop)
              else: T(0)
            let localR = rotate(invRotR, pt - sim.pos)
            let fid = mf.points[pIdx].featureId

            var jnInit = T(0)
            var jt1Init = T(0)
            var jt2Init = T(0)
            if wsEnabled and (not isBounce) and c.raWarmPrev.len > 0:
              var bestIdx = -1
              var bestDistSq = matchRadSq
              for p in 0 ..< c.raWarmPrev.len:
                if c.raWarmPrev[p].artIdx != int32(aIdx) or
                   c.raWarmPrev[p].linkIdx != int32(lIdx) or
                   c.raWarmPrev[p].rBindIdx != int32(rBindIdx):
                  continue
                if fid != 0'u64 and c.raWarmPrev[p].featureId == fid:
                  bestIdx = p
                  break
                let dSq = lengthSq(c.raWarmPrev[p].localOnRigid - localR)
                if dSq < bestDistSq:
                  bestDistSq = dSq
                  bestIdx = p
              if bestIdx >= 0:
                let prev = c.raWarmPrev[bestIdx]
                jnInit = max(T(0), prev.jn * wsScale)
                let (rj1, rj2) = reprojectTangentImpulse(
                  prev.normal, nOnR, prev.jt1 * wsScale, prev.jt2 * wsScale
                )
                jt1Init = rj1
                jt2Init = rj2
                let maxJt = fric * jnInit
                let jtLen = sqrt(jt1Init * jt1Init + jt2Init * jt2Init)
                if jtLen > maxJt and jtLen > T(1e-24):
                  let sc = maxJt / jtLen
                  jt1Init *= sc
                  jt2Init *= sc
                inc c.raWarmHits

            c.raContacts.add(RaContact[T](
              rBindIdx: int32(rBindIdx), rDense: int32(dIdx),
              artIdx: int32(aIdx), linkIdx: int32(lIdx),
              featureId: fid, localOnRigid: localR,
              pt: pt, nOnRigid: nOnR, t1: t1, t2: t2, pen: penVal,
              targetVn: tVn, fric: fric,
              jnAcc: jnInit, jt1Acc: jt1Init, jt2Acc: jt2Init,
            ))

  if c.raContacts.len == 0:
    swap(c.raWarmPrev, c.raWarmCurr)
    return

  ensureArtKReady(c, arts, reuseArtK)

  # Apply warm-start impulses before PGS iterations
  if c.raWarmHits > 0:
    for ci in 0 ..< c.raContacts.len:
      let ct = c.raContacts[ci]
      let imp = ct.nOnRigid * ct.jnAcc + ct.t1 * ct.jt1Acc + ct.t2 * ct.jt2Acc
      if lengthSq(imp) > T(0):
        let dIdx = int(ct.rDense)
        let aIdx = int(ct.artIdx)
        let lIdx = int(ct.linkIdx)
        template sim(): untyped = w.arena.sims[dIdx]
        let xW = arts[aIdx].xWorld[lIdx]
        let rRigid = ct.pt - sim.pos
        let vRigB = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid)
        let vArtB = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
        let vRelB = vRigB - vArtB
        let vt1B = dot(vRelB, ct.t1)
        let vt2B = dot(vRelB, ct.t2)
        if sim.kind == btDynamic and sim.invMass > T(0):
          w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + imp * sim.invMass
          w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * cross(rRigid, imp)
          w.wakeBody(c.rigidBinds[ct.rBindIdx].handle)
        arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -imp))
        let vRigA = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid)
        let vArtA = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
        let vRelA = vRigA - vArtA
        let vt1A = dot(vRelA, ct.t1)
        let vt2A = dot(vRelA, ct.t2)
        c.raContacts[ci].frictionEnergyJ -= T(0.5) * ((vt1B + vt1A) * ct.jt1Acc + (vt2B + vt2A) * ct.jt2Acc)

  let nIters = max(1, c.cfg.rigidArtPgsIters)
  for _ in 0 ..< nIters:
    for ci in 0 ..< c.raContacts.len:
      let ct = c.raContacts[ci]
      let dIdx = int(ct.rDense)
      let aIdx = int(ct.artIdx)
      let lIdx = int(ct.linkIdx)
      template sim(): untyped = w.arena.sims[dIdx]
      let isRigidDyn = sim.kind == btDynamic and sim.invMass > T(0)
      let xW = arts[aIdx].xWorld[lIdx]
      let vArt = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
      let rRigid = ct.pt - sim.pos
      let vRigid = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid)
      let vn = dot(vRigid - vArt, ct.nOnRigid)

      var kRigid = T(0)
      if isRigidDyn:
        let rn = cross(rRigid, ct.nOnRigid)
        kRigid = sim.invMass + dot(rn, sim.invInertiaWorld * rn)
      let wN = worldPointWrenchInLink(xW, ct.pt, ct.nOnRigid)
      let kArt = quadFormMat6(c.artKDiag[aIdx][lIdx], wN)
      let kTot = kRigid + kArt
      if kTot <= T(1e-24): continue

      let dJnRaw = (ct.targetVn - vn) / kTot
      let newJn = max(T(0), c.raContacts[ci].jnAcc + dJnRaw)
      let dJn = newJn - c.raContacts[ci].jnAcc
      c.raContacts[ci].jnAcc = newJn
      if dJn != T(0):
        let impN = ct.nOnRigid * dJn
        if isRigidDyn:
          w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + impN * sim.invMass
          w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * cross(rRigid, impN)
          w.wakeBody(c.rigidBinds[ct.rBindIdx].handle)
        arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -impN))

      if ct.fric > T(0) and c.raContacts[ci].jnAcc > T(0):
        let vArt2 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
        let vRigid2 = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid)
        let vRel2 = vRigid2 - vArt2
        let vt1 = dot(vRel2, ct.t1)
        let vt2 = dot(vRel2, ct.t2)

        var kRigT1 = T(0); var kRigT2 = T(0)
        if isRigidDyn:
          let rt1 = cross(rRigid, ct.t1)
          let rt2 = cross(rRigid, ct.t2)
          kRigT1 = sim.invMass + dot(rt1, sim.invInertiaWorld * rt1)
          kRigT2 = sim.invMass + dot(rt2, sim.invInertiaWorld * rt2)
        let wT1 = worldPointWrenchInLink(xW, ct.pt, ct.t1)
        let wT2 = worldPointWrenchInLink(xW, ct.pt, ct.t2)
        let kTotT1 = kRigT1 + quadFormMat6(c.artKDiag[aIdx][lIdx], wT1)
        let kTotT2 = kRigT2 + quadFormMat6(c.artKDiag[aIdx][lIdx], wT2)
        var newJt1 = c.raContacts[ci].jt1Acc + (if kTotT1 > T(1e-24): -vt1 / kTotT1 else: T(0))
        var newJt2 = c.raContacts[ci].jt2Acc + (if kTotT2 > T(1e-24): -vt2 / kTotT2 else: T(0))
        let maxJt = ct.fric * c.raContacts[ci].jnAcc
        let jtLen = sqrt(newJt1 * newJt1 + newJt2 * newJt2)
        if jtLen > maxJt and jtLen > T(1e-24):
          let sc = maxJt / jtLen
          newJt1 *= sc
          newJt2 *= sc
        let dJt1 = newJt1 - c.raContacts[ci].jt1Acc
        let dJt2 = newJt2 - c.raContacts[ci].jt2Acc
        c.raContacts[ci].jt1Acc = newJt1
        c.raContacts[ci].jt2Acc = newJt2
        let appliedJt = ct.t1 * dJt1 + ct.t2 * dJt2
        if lengthSq(appliedJt) > T(0):
          let vRigT = vRigid2 - ct.nOnRigid * dot(vRigid2, ct.nOnRigid)
          let vArtT = vArt2 - ct.nOnRigid * dot(vArt2, ct.nOnRigid)
          let spdR = length(vRigT); let spdA = length(vArtT)
          if spdR > c.raContacts[ci].sweepSpeedA: c.raContacts[ci].sweepSpeedA = spdR
          if spdA > c.raContacts[ci].sweepSpeedB: c.raContacts[ci].sweepSpeedB = spdA
          if isRigidDyn:
            w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + appliedJt * sim.invMass
            w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * cross(rRigid, appliedJt)
          arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -appliedJt))
          let vArt3 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
          let vRigid3 = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid)
          let vRel3 = vRigid3 - vArt3
          let vt1A = dot(vRel3, ct.t1)
          let vt2A = dot(vRel3, ct.t2)
          c.raContacts[ci].frictionEnergyJ -= T(0.5) * ((vt1 + vt1A) * dJt1 + (vt2 + vt2A) * dJt2)

  for ci in 0 ..< c.raContacts.len:
    let ct = c.raContacts[ci]
    c.raWarmCurr.add(RaWarmEntry[T](
      artIdx: ct.artIdx, linkIdx: ct.linkIdx, rBindIdx: ct.rBindIdx,
      featureId: ct.featureId, localOnRigid: ct.localOnRigid,
      normal: ct.nOnRigid, jn: ct.jnAcc, jt1: ct.jt1Acc, jt2: ct.jt2Acc,
    ))
  swap(c.raWarmPrev, c.raWarmCurr)

func packSaWarmKey*(aIdx, lIdx, sIdx, vIdx: int): uint64 {.inline.} =
  cgFc.packSaWarmKey(aIdx, lIdx, sIdx, vIdx)

func reprojectSaTangent[T: SomeFloat](
  prevNormal, currNormal: Vec3[T]; prevJt1, prevJt2: T
): tuple[jt1, jt2: T] {.inline.} =
  let (pt1, pt2) = duffOnb(prevNormal)
  let jtWorld = pt1 * prevJt1 + pt2 * prevJt2
  let (ct1, ct2) = duffOnb(currNormal)
  (dot(jtWorld, ct1), dot(jtWorld, ct2))

# --- Direct Soft-Articulation 2-Way Contact (AABB + testVertexVsShape + Featherstone K_L + SaWarmCache + PGS + Pushback) ---
proc resolveSoftArtContacts*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  softs: var openArray[SoftBody[T]];
  arts: var openArray[Articulation[T]];
  subDt: T;
  reuseArtK: bool = false;
) =
  c.saContacts.setLen(0)
  c.saWarmCurr.setLen(0)
  c.saWarmHits = 0
  let ns = softs.len
  let na = arts.len
  if ns == 0 or na == 0:
    swap(c.saWarmPrev, c.saWarmCurr)
    c.saPrevSubDt = subDt
    return

  if c.softAabbs.len != ns: c.softAabbs.setLen(ns)
  for sIdx in 0 ..< ns:
    let nv = softs[sIdx].localPos.len
    if nv == 0:
      c.softAabbs[sIdx] = Aabb[T](min: zeroVec3[T](), max: zeroVec3[T]())
      continue
    let orig = softs[sIdx].origin
    let vr = softs[sIdx].vertexRadius
    var bMin = orig + softs[sIdx].localPos[0]
    var bMax = bMin
    for v in 1 ..< nv:
      let p = orig + softs[sIdx].localPos[v]
      if p.x < bMin.x: bMin.x = p.x
      if p.y < bMin.y: bMin.y = p.y
      if p.z < bMin.z: bMin.z = p.z
      if p.x > bMax.x: bMax.x = p.x
      if p.y > bMax.y: bMax.y = p.y
      if p.z > bMax.z: bMax.z = p.z
    let pad = vec3(vr, vr, vr)
    c.softAabbs[sIdx] = Aabb[T](min: bMin - pad, max: bMax + pad)

  let wsEnabled = c.cfg.enableSoftArtWarmStart and c.cfg.softArtWarmStartScale > T(0) and c.saWarmPrev.len > 0
  let dtRatio =
    if c.cfg.softArtUseDtRatio and c.saPrevSubDt > T(1e-9):
      clamp(subDt / c.saPrevSubDt, T(0.25), T(2.0))
    else:
      T(1)
  let effWsScale = c.cfg.softArtWarmStartScale * dtRatio
  let biasRate =
    if c.cfg.softArtBaumgarte > T(0):
      let rawRate = c.cfg.softArtBaumgarte / subDt
      if c.cfg.softArtMaxBiasRate > T(0): min(rawRate, c.cfg.softArtMaxBiasRate) else: rawRate
    else: T(0)
  let restThresh = c.cfg.softArtRestitutionThresh
  var prevCursor = 0
  let prevLen = c.saWarmPrev.len

  for aIdx in 0 ..< na:
    arts[aIdx].forwardKinematics()
    let nL = arts[aIdx].links.len
    for lIdx in 0 ..< nL:
      template link(): untyped = arts[aIdx].links[lIdx]
      if not link.hasCollider: continue
      let xW = arts[aIdx].xWorld[lIdx]
      let linkXf = transform(arts[aIdx].qWorld[lIdx], xW.r) * link.colliderOffset
      let linkAabb = computeAabb(link.shape, linkXf)
      let rest = max(c.cfg.softArtRestitution, link.restitution)
      let baseFric =
        if c.cfg.softArtFriction > T(0) and link.friction > T(0):
          sqrt(c.cfg.softArtFriction * link.friction)
        else: T(0)
      let hasArtTherm = aIdx < c.artLinkThermal.len and lIdx < c.artLinkThermal[aIdx].len and c.artLinkThermal[aIdx][lIdx].enabled
      for sIdx in 0 ..< ns:
        if softs[sIdx].localPos.len == 0: continue
        var fric = baseFric
        block:
          let hasS = sIdx < c.softThermal.len and c.softThermal[sIdx].enabled
          if (hasS and c.softThermal[sIdx].frictionModel.kind != tfmNone) or
             (hasArtTherm and c.artLinkThermal[aIdx][lIdx].frictionModel.kind != tfmNone):
            let stS = if hasS: c.softThermal[sIdx] else: defaultSolidThermal[T]()
            let stA = if hasArtTherm: c.artLinkThermal[aIdx][lIdx] else: defaultSolidThermal[T]()
            let eS = if stS.thermalEffusivity > T(0): stS.thermalEffusivity
                     elif stS.conductivity > T(0) and stS.volumetricHeatCapacity > T(0): sqrt(stS.conductivity * stS.volumetricHeatCapacity)
                     else: T(0)
            let eA = if stA.thermalEffusivity > T(0): stA.thermalEffusivity
                     elif stA.conductivity > T(0) and stA.volumetricHeatCapacity > T(0): sqrt(stA.conductivity * stA.volumetricHeatCapacity)
                     else: T(0)
            fric = combineThermalFriction(
              stS.frictionModel, c.cfg.softArtFriction, stS.temp, eS, stS.conductivity,
              stA.frictionModel, link.friction, stA.temp, eA, stA.conductivity,
            )
        if not overlaps(linkAabb, c.softAabbs[sIdx]): continue
        let vRad = softs[sIdx].vertexRadius
        let orig = softs[sIdx].origin
        for vIdx in 0 ..< softs[sIdx].localPos.len:
          let pWorld = orig + softs[sIdx].localPos[vIdx]
          let hit = testVertexVsShape(pWorld, vRad, link.shape, linkXf)
          if hit.hit:
            let nOnS = hit.normal
            let (t1, t2) = duffOnb(nOnS)
            # Apply impulse at pWorld on both vertex and link for exact linear & angular momentum conservation
            let vArt0 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], pWorld)
            let vSoft0 = softs[sIdx].vel[vIdx]
            let vn0 = dot(vSoft0 - vArt0, nOnS)
            # Trap 8: only guard elastic bounce when restitution > 0
            let isBounce = rest > T(0) and vn0 < -restThresh
            let tVn =
              if isBounce: -rest * vn0
              elif hit.penetration > c.cfg.softArtSlop and biasRate > T(0):
                biasRate * (hit.penetration - c.cfg.softArtSlop)
              else: T(0)
            let key = packSaWarmKey(aIdx, lIdx, sIdx, vIdx)
            var jnInit = T(0)
            var jt1Init = T(0)
            var jt2Init = T(0)
            if wsEnabled:
              while prevCursor < prevLen and c.saWarmPrev[prevCursor].key < key:
                inc prevCursor
              if prevCursor < prevLen and c.saWarmPrev[prevCursor].key == key:
                let prev = c.saWarmPrev[prevCursor]
                if (not isBounce) and dot(prev.normal, nOnS) > T(0.5):
                  jnInit = max(T(0), prev.jn * effWsScale)
                  let (rj1, rj2) = reprojectSaTangent(
                    prev.normal, nOnS, prev.jt1 * effWsScale, prev.jt2 * effWsScale
                  )
                  jt1Init = rj1
                  jt2Init = rj2
                  let maxJt = fric * jnInit
                  let jtLen = sqrt(jt1Init * jt1Init + jt2Init * jt2Init)
                  if jtLen > maxJt and jtLen > T(1e-24):
                    let sc = maxJt / jtLen
                    jt1Init *= sc; jt2Init *= sc
                  inc c.saWarmHits

            c.saContacts.add(SaContact[T](
              softIdx: int32(sIdx), vertIdx: int32(vIdx),
              artIdx: int32(aIdx), linkIdx: int32(lIdx),
              key: key,
              pt: pWorld, nOnSoft: nOnS, t1: t1, t2: t2,
              pen: hit.penetration, targetVn: tVn, fric: fric,
              jnAcc: jnInit, jt1Acc: jt1Init, jt2Acc: jt2Init,
            ))

  if c.saContacts.len == 0:
    swap(c.saWarmPrev, c.saWarmCurr)
    c.saPrevSubDt = subDt
    return

  ensureArtKReady(c, arts, reuseArtK)

  # Apply warm-started impulses before PGS iterations
  if c.saWarmHits > 0:
    for ci in 0 ..< c.saContacts.len:
      let ct = c.saContacts[ci]
      if ct.jnAcc > T(0) or ct.jt1Acc != T(0) or ct.jt2Acc != T(0):
        let imp = ct.nOnSoft * ct.jnAcc + ct.t1 * ct.jt1Acc + ct.t2 * ct.jt2Acc
        let sIdx = int(ct.softIdx)
        let vIdx = int(ct.vertIdx)
        let wSoft = softs[sIdx].invMass[vIdx]
        let aIdx = int(ct.artIdx)
        let lIdx = int(ct.linkIdx)
        let xW = arts[aIdx].xWorld[lIdx]
        let vSoftB = softs[sIdx].vel[vIdx]
        let vArtB = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
        let vRelB = vSoftB - vArtB
        let vt1B = dot(vRelB, ct.t1)
        let vt2B = dot(vRelB, ct.t2)
        if wSoft > T(0):
          softs[sIdx].vel[vIdx] = softs[sIdx].vel[vIdx] + imp * wSoft
        arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -imp))
        let vSoftA = softs[sIdx].vel[vIdx]
        let vArtA = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
        let vRelA = vSoftA - vArtA
        let vt1A = dot(vRelA, ct.t1)
        let vt2A = dot(vRelA, ct.t2)
        c.saContacts[ci].frictionEnergyJ -= T(0.5) * ((vt1B + vt1A) * ct.jt1Acc + (vt2B + vt2A) * ct.jt2Acc)

  let nIters = max(1, c.cfg.softArtPgsIters)
  for _ in 0 ..< nIters:
    for ci in 0 ..< c.saContacts.len:
      let ct = c.saContacts[ci]
      let sIdx = int(ct.softIdx)
      let vIdx = int(ct.vertIdx)
      let aIdx = int(ct.artIdx)
      let lIdx = int(ct.linkIdx)
      let wSoft = softs[sIdx].invMass[vIdx]
      let xW = arts[aIdx].xWorld[lIdx]
      let vArt = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
      let vSoft = softs[sIdx].vel[vIdx]
      let vn = dot(vSoft - vArt, ct.nOnSoft)

      let wN = worldPointWrenchInLink(xW, ct.pt, ct.nOnSoft)
      let kArt = quadFormMat6(c.artKDiag[aIdx][lIdx], wN)
      let kTot = wSoft + kArt
      if kTot <= T(1e-24): continue

      let dJnRaw = (ct.targetVn - vn) / kTot
      let newJn = max(T(0), c.saContacts[ci].jnAcc + dJnRaw)
      let dJn = newJn - c.saContacts[ci].jnAcc
      c.saContacts[ci].jnAcc = newJn
      if dJn != T(0):
        let impN = ct.nOnSoft * dJn
        if wSoft > T(0):
          softs[sIdx].vel[vIdx] = softs[sIdx].vel[vIdx] + impN * wSoft
        arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -impN))

      if ct.fric > T(0) and c.saContacts[ci].jnAcc > T(0):
        let vArt2 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
        let vSoft2 = softs[sIdx].vel[vIdx]
        let vRel2 = vSoft2 - vArt2
        let vt1 = dot(vRel2, ct.t1)
        let vt2 = dot(vRel2, ct.t2)

        let wT1 = worldPointWrenchInLink(xW, ct.pt, ct.t1)
        let wT2 = worldPointWrenchInLink(xW, ct.pt, ct.t2)
        let kTotT1 = wSoft + quadFormMat6(c.artKDiag[aIdx][lIdx], wT1)
        let kTotT2 = wSoft + quadFormMat6(c.artKDiag[aIdx][lIdx], wT2)
        var newJt1 = c.saContacts[ci].jt1Acc + (if kTotT1 > T(1e-24): -vt1 / kTotT1 else: T(0))
        var newJt2 = c.saContacts[ci].jt2Acc + (if kTotT2 > T(1e-24): -vt2 / kTotT2 else: T(0))
        let maxJt = ct.fric * c.saContacts[ci].jnAcc
        let jtLen = sqrt(newJt1 * newJt1 + newJt2 * newJt2)
        if jtLen > maxJt and jtLen > T(1e-24):
          let sc = maxJt / jtLen
          newJt1 *= sc
          newJt2 *= sc
        let dJt1 = newJt1 - c.saContacts[ci].jt1Acc
        let dJt2 = newJt2 - c.saContacts[ci].jt2Acc
        c.saContacts[ci].jt1Acc = newJt1
        c.saContacts[ci].jt2Acc = newJt2
        let appliedJt = ct.t1 * dJt1 + ct.t2 * dJt2
        if lengthSq(appliedJt) > T(0):
          let vSoftT = vSoft2 - ct.nOnSoft * dot(vSoft2, ct.nOnSoft)
          let vArtT = vArt2 - ct.nOnSoft * dot(vArt2, ct.nOnSoft)
          let spdS = length(vSoftT); let spdA = length(vArtT)
          if spdS > c.saContacts[ci].sweepSpeedA: c.saContacts[ci].sweepSpeedA = spdS
          if spdA > c.saContacts[ci].sweepSpeedB: c.saContacts[ci].sweepSpeedB = spdA
          if wSoft > T(0):
            softs[sIdx].vel[vIdx] = softs[sIdx].vel[vIdx] + appliedJt * wSoft
          arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -appliedJt))
          let vArt3 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
          let vSoft3 = softs[sIdx].vel[vIdx]
          let vRel3 = vSoft3 - vArt3
          let vt1A = dot(vRel3, ct.t1)
          let vt2A = dot(vRel3, ct.t2)
          c.saContacts[ci].frictionEnergyJ -= T(0.5) * ((vt1 + vt1A) * dJt1 + (vt2 + vt2A) * dJt2)

  # Mass-weighted positional pushback (reduces gravity sag without altering velocities)
  let pushFrac = c.cfg.softArtPosPushFrac
  if pushFrac > T(0):
    let slop = c.cfg.softArtSlop
    for ci in 0 ..< c.saContacts.len:
      let ct = c.saContacts[ci]
      let excess = ct.pen - slop
      if excess <= T(0): continue
      let sIdx = int(ct.softIdx)
      let vIdx = int(ct.vertIdx)
      let wSoft = softs[sIdx].invMass[vIdx]
      if wSoft <= T(0): continue
      let aIdx = int(ct.artIdx)
      let lIdx = int(ct.linkIdx)
      let wN = worldPointWrenchInLink(arts[aIdx].xWorld[lIdx], ct.pt, ct.nOnSoft)
      let kArt = quadFormMat6(c.artKDiag[aIdx][lIdx], wN)
      let denom = wSoft + kArt
      if denom > T(1e-24):
        let dp = ct.nOnSoft * (pushFrac * (wSoft / denom) * excess)
        softs[sIdx].localPos[vIdx] = softs[sIdx].localPos[vIdx] + dp
        softs[sIdx].prevLocalPos[vIdx] = softs[sIdx].prevLocalPos[vIdx] + dp

  # Persist sorted warm-start cache for next substep (zero-alloc)
  for ci in 0 ..< c.saContacts.len:
    let ct = c.saContacts[ci]
    c.saWarmCurr.add(SaWarmEntry[T](
      key: ct.key,
      normal: ct.nOnSoft,
      jn: ct.jnAcc,
      jt1: ct.jt1Acc,
      jt2: ct.jt2Acc,
    ))
  swap(c.saWarmPrev, c.saWarmCurr)
  c.saPrevSubDt = subDt

# --- Slice 19: Unified Multiphase Cleary XSPH, Vorticity Confinement & Akinci Cohesion ---
type
  UnifiedFluidXsphCtx[T: SomeFloat] = object
    vol0, m, rho0, xsphC, vortEps, h, h2, invH, cW, cGradW, subDt, normEps: T
    isMultiphase, useSlab, ffHasOv, hasCohesion: bool
    ffMax: int32
    nPhases: int
    kernel: FluidKernel[T]
    px, py, pz: ptr UncheckedArray[T]
    vx, vy, vz: ptr UncheckedArray[T]
    rho: ptr UncheckedArray[T]
    vortX, vortY, vortZ, vortMag: ptr UncheckedArray[T]
    dpx, dpy, dpz: ptr UncheckedArray[T]
    pMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    cohesionMat: ptr UncheckedArray[T]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffOff, ffIdx: ptr UncheckedArray[int32]

proc unifiedVortCurlWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr UnifiedFluidXsphCtx[T]](rawCtx)
  let isWendland = c.kernel.kind == fkWendlandC2
  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    var wx = T(0); var wy = T(0); var wz = T(0)

    template accumVort(jRaw: int32) =
      let j = int(jRaw)
      if j != i:
        let rx = xi - c.px[j]; let ry = yi - c.py[j]; let rz = zi - c.pz[j]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2 and r2 > T(0):
          let r = sqrt(r2)
          var gx, gy, gz: T
          if isWendland:
            let d = T(1) - r * c.invH
            let gs = c.cGradW * (d * d * d)
            gx = rx * gs; gy = ry * gs; gz = rz * gs
          else:
            let g = evalGradW(c.kernel, vec3(rx, ry, rz), r)
            gx = g.x; gy = g.y; gz = g.z
          let dvx = c.vx[j] - vxi; let dvy = c.vy[j] - vyi; let dvz = c.vz[j] - vzi
          wx += dvy * gz - dvz * gy
          wy += dvz * gx - dvx * gz
          wz += dvx * gy - dvy * gx

    if c.useSlab:
      let cnt = int(c.ffCnt[i]); let base = i * int(c.ffMax)
      let lim = min(cnt, int(c.ffMax))
      for k in 0 ..< lim: accumVort(c.ffSlab[base + k])
      if c.ffHasOv and cnt > int(c.ffMax):
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumVort(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accumVort(c.ffIdx[e])

    c.vortX[i] = wx; c.vortY[i] = wy; c.vortZ[i] = wz
    c.vortMag[i] = sqrt(wx * wx + wy * wy + wz * wz)

proc unifiedXsphCohesionWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr UnifiedFluidXsphCtx[T]](rawCtx)
  let vortNormEps = when T is float32: T(1e-4) else: T(1e-7)
  let isWendland = c.kernel.kind == fkWendlandC2
  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    var dvx = T(0); var dvy = T(0); var dvz = T(0)
    var ex = T(0); var ey = T(0); var ez = T(0)

    if c.isMultiphase:
      let pi = int(c.phaseId[i])
      let phI = c.phases[pi]
      let mi = c.pMass[i]
      let ci = phI.xsphViscosity
      let vortEpsI = phI.vorticityEps
      let phiI = max(c.rho[i] / phI.restDensity, T(0.5))

      template accumMp(jRaw: int32) =
        let j = int(jRaw)
        if j != i:
          let rx = xi - c.px[j]; let ry = yi - c.py[j]; let rz = zi - c.pz[j]
          let r2 = rx * rx + ry * ry + rz * rz
          if r2 < c.h2:
            let r = sqrt(r2)
            let pj = int(c.phaseId[j])
            let mj = c.pMass[j]
            if ci > T(0):
              let phJ = c.phases[pj]
              let cj = phJ.xsphViscosity
              if cj > T(0):
                let cIJ = (T(2) * ci * cj) / (ci + cj)
                let phiJ = max(c.rho[j] / phJ.restDensity, T(0.5))
                let w =
                  if isWendland:
                    let q = r * c.invH
                    let d = T(1) - q
                    let d2 = d * d
                    c.cW * (d2 * d2) * (T(1) + T(4) * q)
                  else:
                    evalW(c.kernel, r)
                let s = cIJ * (T(2) * mj / (mi + mj)) * (T(2) * c.vol0 / (phiI + phiJ)) * w
                dvx += (c.vx[j] - vxi) * s
                dvy += (c.vy[j] - vyi) * s
                dvz += (c.vz[j] - vzi) * s
            if c.hasCohesion and r > c.normEps:
              let gam = c.cohesionMat[pi * c.nPhases + pj]
              if gam != T(0):
                let cVal = evalCohesionC(r, c.h)
                if cVal != T(0):
                  let sc = -gam * mj * cVal * c.subDt / r
                  dvx += rx * sc; dvy += ry * sc; dvz += rz * sc
            if vortEpsI > T(0) and r > T(0):
              if isWendland:
                let d = T(1) - r * c.invH
                let gs = c.cGradW * (d * d * d) * c.vortMag[j] * c.vol0
                ex += rx * gs; ey += ry * gs; ez += rz * gs
              else:
                let g = evalGradW(c.kernel, vec3(rx, ry, rz), r)
                let sc = c.vortMag[j] * c.vol0
                ex += g.x * sc; ey += g.y * sc; ez += g.z * sc

      if c.useSlab:
        let cnt = int(c.ffCnt[i]); let base = i * int(c.ffMax)
        let lim = min(cnt, int(c.ffMax))
        for k in 0 ..< lim: accumMp(c.ffSlab[base + k])
        if c.ffHasOv and cnt > int(c.ffMax):
          for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumMp(c.ffOvIdx[e])
      else:
        for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accumMp(c.ffIdx[e])

      var vnx = vxi + dvx; var vny = vyi + dvy; var vnz = vzi + dvz
      if vortEpsI > T(0):
        let eLen = sqrt(ex * ex + ey * ey + ez * ez)
        if eLen > vortNormEps:
          let invE = T(1) / eLen
          let nx = ex * invE; let ny = ey * invE; let nz = ez * invE
          let wx = c.vortX[i]; let wy = c.vortY[i]; let wz = c.vortZ[i]
          vnx += (ny * wz - nz * wy) * vortEpsI * c.subDt
          vny += (nz * wx - nx * wz) * vortEpsI * c.subDt
          vnz += (nx * wy - ny * wx) * vortEpsI * c.subDt
      c.dpx[i] = vnx; c.dpy[i] = vny; c.dpz[i] = vnz
    else:
      # Single-phase momentum-conserving symmetric XSPH: 2*m / (rho_i + rho_j)
      let rhoI = max(c.rho[i], T(0.5) * c.rho0)
      let ci = c.xsphC
      let vortEpsI = c.vortEps

      template accumSp(jRaw: int32) =
        let j = int(jRaw)
        if j != i:
          let rx = xi - c.px[j]; let ry = yi - c.py[j]; let rz = zi - c.pz[j]
          let r2 = rx * rx + ry * ry + rz * rz
          if r2 < c.h2:
            let r = sqrt(r2)
            if ci > T(0):
              let rhoJ = max(c.rho[j], T(0.5) * c.rho0)
              let w =
                if isWendland:
                  let q = r * c.invH
                  let d = T(1) - q
                  let d2 = d * d
                  c.cW * (d2 * d2) * (T(1) + T(4) * q)
                else:
                  evalW(c.kernel, r)
              let s = ci * (T(2) * c.m / (rhoI + rhoJ)) * w
              dvx += (c.vx[j] - vxi) * s
              dvy += (c.vy[j] - vyi) * s
              dvz += (c.vz[j] - vzi) * s
            if vortEpsI > T(0) and r > T(0):
              let vj = c.m / max(c.rho[j], T(0.5) * c.rho0)
              if isWendland:
                let d = T(1) - r * c.invH
                let gs = c.cGradW * (d * d * d) * c.vortMag[j] * vj
                ex += rx * gs; ey += ry * gs; ez += rz * gs
              else:
                let g = evalGradW(c.kernel, vec3(rx, ry, rz), r)
                let sc = c.vortMag[j] * vj
                ex += g.x * sc; ey += g.y * sc; ez += g.z * sc

      if c.useSlab:
        let cnt = int(c.ffCnt[i]); let base = i * int(c.ffMax)
        let lim = min(cnt, int(c.ffMax))
        for k in 0 ..< lim: accumSp(c.ffSlab[base + k])
        if c.ffHasOv and cnt > int(c.ffMax):
          for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumSp(c.ffOvIdx[e])
      else:
        for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accumSp(c.ffIdx[e])

      var vnx = vxi + dvx; var vny = vyi + dvy; var vnz = vzi + dvz
      if vortEpsI > T(0):
        let eLen = sqrt(ex * ex + ey * ey + ez * ez)
        if eLen > vortNormEps:
          let invE = T(1) / eLen
          let nx = ex * invE; let ny = ey * invE; let nz = ez * invE
          let wx = c.vortX[i]; let wy = c.vortY[i]; let wz = c.vortZ[i]
          vnx += (ny * wz - nz * wy) * vortEpsI * c.subDt
          vny += (nz * wx - nx * wz) * vortEpsI * c.subDt
          vnz += (nx * wy - ny * wx) * vortEpsI * c.subDt
      c.dpx[i] = vnx; c.dpy[i] = vny; c.dpz[i] = vnz

proc applyUnifiedFluidXsphCohesion*[T: SomeFloat](
  f: var PbfFluidSystem[T]; subDt: T; useSlab: bool; pool: ptr ForkJoinPool
) =
  ## Runs unified Cleary harmonic-mean multiphase XSPH, Macklin-Muller vorticity
  ## confinement, and Akinci (2013) inter-phase cohesion over existing PbfScratch
  ## SoA buffers (zero new scratch fields, Slab & CSR, serial & ForkJoinPool parallel).
  let nf = f.pos.len
  if nf == 0 or subDt <= T(0): return

  let hasCohesion = f.isMultiphase and f.cohesionMatrix.len == f.phases.len * f.phases.len and f.phases.len > 0
  var anyXsph = false
  var anyVort = false
  if f.isMultiphase:
    for p in 0 ..< f.phases.len:
      if f.phases[p].xsphViscosity > T(0): anyXsph = true
      if f.phases[p].vorticityEps > T(0): anyVort = true
  else:
    anyXsph = f.cfg.xsphViscosity > T(0)
    anyVort = f.cfg.vorticityEps > T(0)
  if not (anyXsph or anyVort or hasCohesion): return

  # Trap 5: pack predX/Y/Z and velX/Y/Z from f.pos / f.vel
  for i in 0 ..< nf:
    f.scratch.predX[i] = f.pos[i].x
    f.scratch.predY[i] = f.pos[i].y
    f.scratch.predZ[i] = f.pos[i].z
    f.scratch.velX[i] = f.vel[i].x
    f.scratch.velY[i] = f.vel[i].y
    f.scratch.velZ[i] = f.vel[i].z

  let sp = f.cfg.particleSpacing
  let normEps = when T is float32: T(1e-6) else: T(1e-12)
  var ctx = UnifiedFluidXsphCtx[T](
    vol0: sp * sp * sp,
    m: f.particleMass,
    rho0: f.cfg.restDensity,
    xsphC: f.cfg.xsphViscosity,
    vortEps: f.cfg.vorticityEps,
    h: f.kernel.h, h2: f.kernel.h2, invH: f.kernel.invH,
    cW: f.kernel.cW, cGradW: f.kernel.cGradW,
    subDt: subDt, normEps: normEps,
    isMultiphase: f.isMultiphase,
    useSlab: useSlab,
    ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
    hasCohesion: hasCohesion,
    ffMax: f.scratch.ffSlab.maxSlab,
    nPhases: f.phases.len,
    kernel: f.kernel,
    px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
    py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
    pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
    vx: cast[ptr UncheckedArray[T]](addr f.scratch.velX[0]),
    vy: cast[ptr UncheckedArray[T]](addr f.scratch.velY[0]),
    vz: cast[ptr UncheckedArray[T]](addr f.scratch.velZ[0]),
    rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    vortX: cast[ptr UncheckedArray[T]](addr f.scratch.vortX[0]),
    vortY: cast[ptr UncheckedArray[T]](addr f.scratch.vortY[0]),
    vortZ: cast[ptr UncheckedArray[T]](addr f.scratch.vortZ[0]),
    vortMag: cast[ptr UncheckedArray[T]](addr f.scratch.vortMag[0]),
    dpx: cast[ptr UncheckedArray[T]](addr f.scratch.dpX[0]),
    dpy: cast[ptr UncheckedArray[T]](addr f.scratch.dpY[0]),
    dpz: cast[ptr UncheckedArray[T]](addr f.scratch.dpZ[0]),
    pMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if f.isMultiphase and f.phases.len > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    cohesionMat: if hasCohesion: cast[ptr UncheckedArray[T]](addr f.cohesionMatrix[0]) else: nil,
    ffCnt: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]) else: nil,
    ffSlab: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]) else: nil,
    ffOvOff: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]) else: nil,
    ffOvIdx: if useSlab and f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    ffOff: if not useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
    ffIdx: if not useSlab and f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
  )

  if anyVort:
    if pool != nil:
      pool[].parallelFor(nf, 64, unifiedVortCurlWorker[T], addr ctx)
    else:
      unifiedVortCurlWorker[T](0, nf, addr ctx)
  if pool != nil:
    pool[].parallelFor(nf, 64, unifiedXsphCohesionWorker[T], addr ctx)
  else:
    unifiedXsphCohesionWorker[T](0, nf, addr ctx)

  for i in 0 ..< nf:
    f.vel[i] = vec3(f.scratch.dpX[i], f.scratch.dpY[i], f.scratch.dpZ[i])

# --- Main Unified Stepper (Serial or Parallel via optional pool) ---

# ============================================================================
# Slice 20: Articulation CRBA + Dense Cholesky, Monolithic SPD Viscous PCG,
# Dynamic-Boundary Macklin Granular Friction & Two-Way Solid Thermal Coupling
# ============================================================================

proc artTotalDof*[T: SomeFloat](art: Articulation[T]): int {.inline.} =
  (if art.floatingBase: 6 else: 0) + art.nV

proc artForwardVel*[T: SomeFloat](
  art: Articulation[T]; u: openArray[T]; outV: var seq[SpatialVec[T]]
) =
  ## Computes link spatial velocities v_l = J_l * u in O(L).
  let n = art.links.len
  let baseOff = if art.floatingBase: 6 else: 0
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      outV[0] = spatialVec(vec3(u[0], u[1], u[2]), vec3(u[3], u[4], u[5]))
    else:
      let vp = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(art.xParent[i], outV[link.parent])
      let vOff = baseOff + int(art.vOffset[i])
      case link.jointKind
      of ajFixed: outV[i] = vp
      of ajRevolute: outV[i] = vp + spatialVec(link.axis * u[vOff], zeroVec3[T]())
      of ajPrismatic: outV[i] = vp + spatialVec(zeroVec3[T](), link.axis * u[vOff])
      of ajSpherical: outV[i] = vp + spatialVec(vec3(u[vOff], u[vOff+1], u[vOff+2]), zeroVec3[T]())

proc artMassMatrixVec*[T: SomeFloat](
  art: Articulation[T];
  u: openArray[T];
  vBuf: var seq[SpatialVec[T]];
  fBuf: var seq[SpatialVec[T]];
  outMu: var seq[T];
  addExtraLinkWrench: bool = false,
) =
  ## Computes outMu = M(q) * u (+ J^T fBuf if addExtraLinkWrench) in O(L).
  let n = art.links.len
  let baseOff = if art.floatingBase: 6 else: 0
  artForwardVel(art, u, vBuf)
  for i in 0 ..< n:
    let mv = art.linkInertia[i] * vBuf[i]
    if addExtraLinkWrench:
      fBuf[i] = fBuf[i] + mv
    else:
      fBuf[i] = mv
  for i in countdown(n - 1, 0):
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      outMu[0] = fBuf[0].ang.x; outMu[1] = fBuf[0].ang.y; outMu[2] = fBuf[0].ang.z
      outMu[3] = fBuf[0].lin.x; outMu[4] = fBuf[0].lin.y; outMu[5] = fBuf[0].lin.z
      break
    let vOff = baseOff + int(art.vOffset[i])
    case link.jointKind
    of ajFixed: discard
    of ajRevolute:
      outMu[vOff] = dot(link.axis, fBuf[i].ang) + link.armature * u[vOff]
    of ajPrismatic:
      outMu[vOff] = dot(link.axis, fBuf[i].lin) + link.armature * u[vOff]
    of ajSpherical:
      outMu[vOff]   = fBuf[i].ang.x + link.armature * u[vOff]
      outMu[vOff+1] = fBuf[i].ang.y + link.armature * u[vOff+1]
      outMu[vOff+2] = fBuf[i].ang.z + link.armature * u[vOff+2]
    if link.parent >= 0:
      let p = int(link.parent)
      fBuf[p] = fBuf[p] + applyForceInv(art.xParent[i], fBuf[i])

func addOuterProductSpatial*[T: SomeFloat](
  s: var SpatialInertia[T]; c: T; w: SpatialVec[T]
) {.inline.} =
  ## s += c * (w * w^T) where w = [ang; lin] is a 6D spatial wrench vector.
  let ax = w.ang.x; let ay = w.ang.y; let az = w.ang.z
  let lx = w.lin.x; let ly = w.lin.y; let lz = w.lin.z
  let cax = c * ax; let cay = c * ay; let caz = c * az
  let clx = c * lx; let cly = c * ly; let clz = c * lz
  s.I.cols[0].x += cax * ax; s.I.cols[0].y += cax * ay; s.I.cols[0].z += cax * az
  s.I.cols[1].x += cay * ax; s.I.cols[1].y += cay * ay; s.I.cols[1].z += cay * az
  s.I.cols[2].x += caz * ax; s.I.cols[2].y += caz * ay; s.I.cols[2].z += caz * az
  s.H.cols[0].x += cax * lx; s.H.cols[0].y += cay * lx; s.H.cols[0].z += caz * lx
  s.H.cols[1].x += cax * ly; s.H.cols[1].y += cay * ly; s.H.cols[1].z += caz * ly
  s.H.cols[2].x += cax * lz; s.H.cols[2].y += cay * lz; s.H.cols[2].z += caz * lz
  s.M.cols[0].x += clx * lx; s.M.cols[0].y += clx * ly; s.M.cols[0].z += clx * lz
  s.M.cols[1].x += cly * lx; s.M.cols[1].y += cly * ly; s.M.cols[1].z += cly * lz
  s.M.cols[2].x += clz * lx; s.M.cols[2].y += clz * ly; s.M.cols[2].z += clz * lz

proc assembleArtCrbaEff*[T: SomeFloat](
  art: Articulation[T];
  dLinkSp: openArray[SpatialInertia[T]];
  icBuf: var seq[SpatialInertia[T]];
  outA: var seq[T];
) =
  ## Exact O(L * nDof) CRBA assembly of A_art = M(q) + D_art from I_l^eff = I_l + D_l^sp.
  let n = art.links.len
  let nd = artTotalDof(art)
  let baseOff = if art.floatingBase: 6 else: 0
  for i in 0 ..< nd * nd: outA[i] = T(0)
  for i in 0 ..< n:
    icBuf[i] = art.linkInertia[i] + dLinkSp[i]
  for i in countdown(n - 1, 0):
    let p = int(art.links[i].parent)
    if p >= 0:
      icBuf[p] = icBuf[p] + transformInertiaToParent(art.xParent[i], icBuf[i])

  template projectUp(i: int; colIdx: int; f0: SpatialVec[T]) =
    var f = f0
    var cur = i
    while cur >= 0:
      let link = art.links[cur]
      if cur == 0 and art.floatingBase:
        let vals = [f.ang.x, f.ang.y, f.ang.z, f.lin.x, f.lin.y, f.lin.z]
        for r in 0 ..< 6:
          outA[r * nd + colIdx] = vals[r]
          outA[colIdx * nd + r] = vals[r]
        break
      let vOff = baseOff + int(art.vOffset[cur])
      case link.jointKind
      of ajFixed: discard
      of ajRevolute:
        let val = dot(link.axis, f.ang)
        outA[vOff * nd + colIdx] = val
        outA[colIdx * nd + vOff] = val
      of ajPrismatic:
        let val = dot(link.axis, f.lin)
        outA[vOff * nd + colIdx] = val
        outA[colIdx * nd + vOff] = val
      of ajSpherical:
        let vals = [f.ang.x, f.ang.y, f.ang.z]
        for k in 0 ..< 3:
          outA[(vOff + k) * nd + colIdx] = vals[k]
          outA[colIdx * nd + (vOff + k)] = vals[k]
      if link.parent >= 0:
        f = applyForceInv(art.xParent[cur], f)
        cur = int(link.parent)
      else:
        break

  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      let basis = [
        spatialVec(vec3(T(1), T(0), T(0)), zeroVec3[T]()),
        spatialVec(vec3(T(0), T(1), T(0)), zeroVec3[T]()),
        spatialVec(vec3(T(0), T(0), T(1)), zeroVec3[T]()),
        spatialVec(zeroVec3[T](), vec3(T(1), T(0), T(0))),
        spatialVec(zeroVec3[T](), vec3(T(0), T(1), T(0))),
        spatialVec(zeroVec3[T](), vec3(T(0), T(0), T(1))),
      ]
      for c in 0 ..< 6:
        let f = icBuf[0] * basis[c]
        let vals = [f.ang.x, f.ang.y, f.ang.z, f.lin.x, f.lin.y, f.lin.z]
        for r in 0 ..< 6:
          outA[r * nd + c] = vals[r]
      continue
    let vOff = baseOff + int(art.vOffset[i])
    case link.jointKind
    of ajFixed: discard
    of ajRevolute:
      let s = spatialVec(link.axis, zeroVec3[T]())
      let f = icBuf[i] * s
      projectUp(i, vOff, f)
      outA[vOff * nd + vOff] += link.armature
    of ajPrismatic:
      let s = spatialVec(zeroVec3[T](), link.axis)
      let f = icBuf[i] * s
      projectUp(i, vOff, f)
      outA[vOff * nd + vOff] += link.armature
    of ajSpherical:
      let basis = [
        spatialVec(vec3(T(1), T(0), T(0)), zeroVec3[T]()),
        spatialVec(vec3(T(0), T(1), T(0)), zeroVec3[T]()),
        spatialVec(vec3(T(0), T(0), T(1)), zeroVec3[T]()),
      ]
      for k in 0 ..< 3:
        let f = icBuf[i] * basis[k]
        projectUp(i, vOff + k, f)
        outA[(vOff + k) * nd + (vOff + k)] += link.armature

proc factorDenseCholesky*[T: SomeFloat](A: openArray[T]; n: int; L: var seq[T]): bool =
  ## Lower-triangular Cholesky A = L * L^T (zero-alloc, row-major n x n).
  for i in 0 ..< n * n: L[i] = T(0)
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = A[i * n + j]
      for k in 0 ..< j:
        s -= L[i * n + k] * L[j * n + k]
      if i == j:
        if s <= T(1e-24):
          return false
        L[i * n + j] = sqrt(s)
      else:
        L[i * n + j] = s / L[j * n + j]
  true

proc solveDenseCholesky*[T: SomeFloat](
  L: openArray[T]; n: int; rhs: openArray[T]; yBuf, outX: var seq[T]
) =
  for i in 0 ..< n:
    var s = rhs[i]
    for k in 0 ..< i: s -= L[i * n + k] * yBuf[k]
    yBuf[i] = s / L[i * n + i]
  for i in countdown(n - 1, 0):
    var s = yBuf[i]
    for k in i + 1 ..< n: s -= L[k * n + i] * outX[k]
    outX[i] = s / L[i * n + i]

type
  MpDot3Ctx[T: SomeFloat] = object
    ax, ay, az, bx, by, bz: ptr UncheckedArray[T]
    n: int
    chunkSums: ptr UncheckedArray[T]

  MpDot1Ctx[T: SomeFloat] = object
    a, b: ptr UncheckedArray[T]
    n: int
    chunkSums: ptr UncheckedArray[T]

proc mpDot3ChunkWorker[T: SomeFloat](startChunk, endChunk: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr MpDot3Ctx[T]](rawCtx)
  for ch in startChunk ..< endChunk:
    let s = ch * 64
    let e = min(s + 64, c.n)
    var acc = T(0)
    for i in s ..< e:
      acc += c.ax[i] * c.bx[i] + c.ay[i] * c.by[i] + c.az[i] * c.bz[i]
    c.chunkSums[ch] = acc

proc mpDetDot3[T: SomeFloat](
  ax, ay, az, bx, by, bz: openArray[T]; n: int; chunkSums: var seq[T]; pool: ptr ForkJoinPool
): T =
  if n <= 0: return T(0)
  let nChunks = (n + 63) div 64
  if chunkSums.len < nChunks: chunkSums.setLen(nChunks)
  var ctx = MpDot3Ctx[T](
    ax: cast[ptr UncheckedArray[T]](unsafeAddr ax[0]),
    ay: cast[ptr UncheckedArray[T]](unsafeAddr ay[0]),
    az: cast[ptr UncheckedArray[T]](unsafeAddr az[0]),
    bx: cast[ptr UncheckedArray[T]](unsafeAddr bx[0]),
    by: cast[ptr UncheckedArray[T]](unsafeAddr by[0]),
    bz: cast[ptr UncheckedArray[T]](unsafeAddr bz[0]),
    n: n,
    chunkSums: cast[ptr UncheckedArray[T]](addr chunkSums[0]),
  )
  if pool != nil and nChunks > 1:
    pool[].parallelFor(nChunks, 1, mpDot3ChunkWorker[T], addr ctx)
  else:
    mpDot3ChunkWorker[T](0, nChunks, addr ctx)
  var total = T(0)
  for ch in 0 ..< nChunks: total += chunkSums[ch]
  total

proc mpDot1ChunkWorker[T: SomeFloat](startChunk, endChunk: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr MpDot1Ctx[T]](rawCtx)
  for ch in startChunk ..< endChunk:
    let s = ch * 64
    let e = min(s + 64, c.n)
    var acc = T(0)
    for i in s ..< e:
      acc += c.a[i] * c.b[i]
    c.chunkSums[ch] = acc

proc mpDetDot1[T: SomeFloat](
  a, b: openArray[T]; n: int; chunkSums: var seq[T]; pool: ptr ForkJoinPool
): T =
  if n <= 0: return T(0)
  let nChunks = (n + 63) div 64
  if chunkSums.len < nChunks: chunkSums.setLen(nChunks)
  var ctx = MpDot1Ctx[T](
    a: cast[ptr UncheckedArray[T]](unsafeAddr a[0]),
    b: cast[ptr UncheckedArray[T]](unsafeAddr b[0]),
    n: n,
    chunkSums: cast[ptr UncheckedArray[T]](addr chunkSums[0]),
  )
  if pool != nil and nChunks > 1:
    pool[].parallelFor(nChunks, 1, mpDot1ChunkWorker[T], addr ctx)
  else:
    mpDot1ChunkWorker[T](0, nChunks, addr ctx)
  var total = T(0)
  for ch in 0 ..< nChunks: total += chunkSums[ch]
  total

func mpWPrimeOverR[T: SomeFloat](k: FluidKernel[T]; r2: T): T {.inline.} =
  if k.kind == fkWendlandC2:
    let q = sqrt(r2) * k.invH
    let omq = T(1) - q
    k.cGradW * omq * omq * omq
  else:
    let r = sqrt(r2)
    let g = evalGradW(k, vec3(r, T(0), T(0)), r)
    g.x / r

func rigidWorldInertiaFromSim[T: SomeFloat](rot: Quat[T]; invInertiaBody: Vec3[T]): Mat3[T] {.inline.} =
  ## Exact I_w = R * diag(1/invIx, 1/invIy, 1/invIz) * R^T without 3x3 matrix inversion.
  let ix = if invInertiaBody.x > T(1e-24): T(1) / invInertiaBody.x else: T(1e12)
  let iy = if invInertiaBody.y > T(1e-24): T(1) / invInertiaBody.y else: T(1e12)
  let iz = if invInertiaBody.z > T(1e-24): T(1) / invInertiaBody.z else: T(1e12)
  let R = toMat3(rot)
  let d = Mat3[T](cols: [
    vec3(R.cols[0].x * ix, R.cols[0].y * ix, R.cols[0].z * ix),
    vec3(R.cols[1].x * iy, R.cols[1].y * iy, R.cols[1].z * iy),
    vec3(R.cols[2].x * iz, R.cols[2].y * iz, R.cols[2].z * iz),
  ])
  d * transpose(R)

proc ensureMonolithicScratch[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  nr: int;
  softs: openArray[SoftBody[T]];
  arts: openArray[Articulation[T]];
) =
  if c.rPcgX.len < nr:
    c.rPcgX.setLen(nr); c.rPcgB.setLen(nr); c.rPcgR.setLen(nr)
    c.rPcgZ.setLen(nr); c.rPcgP.setLen(nr); c.rPcgAp.setLen(nr)
    c.rChol6.setLen(nr); c.rA6Buf.setLen(nr); c.rInertiaWorld.setLen(nr); c.rMass.setLen(nr)
  let ns = softs.len
  if c.sPcgX.len < ns:
    c.sPcgX.setLen(ns); c.sPcgB.setLen(ns); c.sPcgR.setLen(ns)
    c.sPcgZ.setLen(ns); c.sPcgP.setLen(ns); c.sPcgAp.setLen(ns)
    c.sDiagInv.setLen(ns)
  for s in 0 ..< ns:
    let nv = softs[s].localPos.len
    if c.sPcgX[s].len < nv:
      c.sPcgX[s].setLen(nv); c.sPcgB[s].setLen(nv); c.sPcgR[s].setLen(nv)
      c.sPcgZ[s].setLen(nv); c.sPcgP[s].setLen(nv); c.sPcgAp[s].setLen(nv)
      c.sDiagInv[s].setLen(nv)
  let na = arts.len
  if c.aPcgX.len < na:
    c.aPcgX.setLen(na); c.aPcgB.setLen(na); c.aPcgR.setLen(na)
    c.aPcgZ.setLen(na); c.aPcgP.setLen(na); c.aPcgAp.setLen(na)
    c.aDLinkSp.setLen(na); c.aIcBuf.setLen(na)
    c.aVBuf.setLen(na); c.aFBuf.setLen(na)
    c.aCrbaA.setLen(na); c.aCholL.setLen(na); c.aCholY.setLen(na)
    c.aUseChol.setLen(na); c.aDiagInv.setLen(na)
  for a in 0 ..< na:
    let nl = arts[a].links.len
    let nd = artTotalDof(arts[a])
    if c.aPcgX[a].len < nd:
      c.aPcgX[a].setLen(nd); c.aPcgB[a].setLen(nd); c.aPcgR[a].setLen(nd)
      c.aPcgZ[a].setLen(nd); c.aPcgP[a].setLen(nd); c.aPcgAp[a].setLen(nd)
      c.aCholY[a].setLen(nd); c.aDiagInv[a].setLen(nd)
    if c.aDLinkSp[a].len < nl:
      c.aDLinkSp[a].setLen(nl); c.aIcBuf[a].setLen(nl)
      c.aVBuf[a].setLen(nl); c.aFBuf[a].setLen(nl)
    if nd <= 32 and c.aCrbaA[a].len < nd * nd:
      c.aCrbaA[a].setLen(nd * nd)
      c.aCholL[a].setLen(nd * nd)

proc applyMonolithicViscousPcg*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: var PbfFluidSystem[T];
  w: var PhysicsWorld[T];
  softs: var openArray[SoftBody[T]];
  arts: var openArray[Articulation[T]];
  subDt: T;
  dbCount: int;
  useSlab: bool;
  pool: ptr ForkJoinPool;
  useArtCholesky: bool = true;
): int =
  ## Monolithic SPD Fluid + Dynamic Rigid + Soft + Articulation Implicit Viscosity PCG.
  ## Exact 6x6 rigid Cholesky, 3x3 soft-vertex inverse, and O(L*nDof) CRBA dense
  ## Cholesky articulation preconditioning. Unconditionally stable across 100:1 light
  ## solids and mu = 1e4 Pa*s, with exact P & L conservation, rigid-body rotation
  ## nullspace, zero steady-state allocs, and bitwise-exact T=1..8 determinism.
  let nf = f.pos.len
  if nf == 0 or subDt <= T(0) or not f.hasActiveImplicitVelocitySolve():
    return 0
  let hasDarcy = f.hasActiveDarcy()
  let hasAnisoDarcy = f.hasActiveAnisoDarcy()
  if hasDarcy:
    f.updateDarcyAlpha()
  if not f.hasActiveRheology():
    return applyRheologyImplicitPcg(f, subDt, useSlab, pool)
  let nr = c.rigidBinds.len
  let ns = c.softBinds.len
  let na = c.artBinds.len
  c.ensureMonolithicScratch(nr, softs, arts)
  evalFluidRheologyMu(f, subDt, useSlab, pool)

  let h2 = f.kernel.h2
  let eps2 = T(0.01) * h2
  let tenDt = T(10) * subDt
  let invRho0Ref = T(1) / f.cfg.restDensity
  let hasStatic = f.staticBoundaryPos.len > 0

  # 1. Initialize fluid, rigid, soft, and articulation unknowns x = u^n and RHS b = M * u^n
  for i in 0 ..< nf:
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let vxi = f.vel[i].x; let vyi = f.vel[i].y; let vzi = f.vel[i].z
    f.scratch.pcgVx[i] = vxi; f.scratch.pcgVy[i] = vyi; f.scratch.pcgVz[i] = vzi
    f.scratch.pcgBx[i] = mi * vxi; f.scratch.pcgBy[i] = mi * vyi; f.scratch.pcgBz[i] = mi * vzi

  for r in 0 ..< nr:
    c.rA6Buf[r] = default(SpatialInertia[T])
    if c.rViews[r].isDyn:
      let dIdx = int(c.rDenseIdx[r])
      let sim = w.arena.sims[dIdx]
      let st = w.arena.states[dIdx]
      let mR = T(1) / sim.invMass
      let Iw = rigidWorldInertiaFromSim(sim.rot, sim.invInertiaBody)
      c.rMass[r] = mR
      c.rInertiaWorld[r] = Iw
      c.rPcgX[r] = spatialVec(st.angVel, st.linVel)
      c.rPcgB[r] = spatialVec(Iw * st.angVel, st.linVel * mR)
      c.rA6Buf[r] = SpatialInertia[T](
        I: Iw,
        H: default(Mat3[T]),
        M: Mat3[T](cols: [
          vec3(mR, T(0), T(0)),
          vec3(T(0), mR, T(0)),
          vec3(T(0), T(0), mR)
        ])
      )
    else:
      c.rMass[r] = T(0)
      c.rPcgX[r] = zeroSpatialVec[T]()
      c.rPcgB[r] = zeroSpatialVec[T]()

  for s in 0 ..< ns:
    let nv = softs[s].localPos.len
    for v in 0 ..< nv:
      let wv = softs[s].invMass[v]
      if wv > T(0):
        let mv = T(1) / wv
        let vv = softs[s].vel[v]
        c.sPcgX[s][v] = vv
        c.sPcgB[s][v] = vv * mv
        c.sDiagInv[s][v] = SymMat3[T](xx: mv, yy: mv, zz: mv)
      else:
        c.sPcgX[s][v] = zeroVec3[T]()
        c.sPcgB[s][v] = zeroVec3[T]()
        c.sDiagInv[s][v] = SymMat3[T]()

  for a in 0 ..< na:
    let nd = artTotalDof(arts[a])
    let baseOff = if arts[a].floatingBase: 6 else: 0
    if arts[a].floatingBase:
      c.aPcgX[a][0] = arts[a].baseVel.ang.x
      c.aPcgX[a][1] = arts[a].baseVel.ang.y
      c.aPcgX[a][2] = arts[a].baseVel.ang.z
      c.aPcgX[a][3] = arts[a].baseVel.lin.x
      c.aPcgX[a][4] = arts[a].baseVel.lin.y
      c.aPcgX[a][5] = arts[a].baseVel.lin.z
    for k in 0 ..< arts[a].nV:
      c.aPcgX[a][baseOff + k] = arts[a].dq[k]
    artMassMatrixVec(arts[a], c.aPcgX[a], c.aVBuf[a], c.aFBuf[a], c.aPcgB[a], addExtraLinkWrench = false)
    for l in 0 ..< arts[a].links.len:
      c.aDLinkSp[a][l] = default(SpatialInertia[T])

  # 2. Assemble fluid 3x3 diagonal blocks (+ monolithic Darcy diagonal), solid preconditioners, and frozen-wall RHS
  for i in 0 ..< nf:
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let vi = f.scratch.rheoVol[i]
    let mui = f.scratch.rheoMuEff[i]
    let xi = f.pos[i].x; let yi = f.pos[i].y; let zi = f.pos[i].z
    let mDiag = if hasDarcy: mi * (T(1) + subDt * f.scratch.darcyAlpha[i]) else: mi
    var a00 = mDiag; var a01 = T(0); var a02 = T(0)
    var a11 = mDiag; var a12 = T(0); var a22 = mDiag
    if hasAnisoDarcy:
      let ad = f.scratch.darcyAlphaTensor[i]
      let mDt = mi * subDt
      a00 += mDt * ad.xx; a01 += mDt * ad.xy; a02 += mDt * ad.xz
      a11 += mDt * ad.yy; a12 += mDt * ad.yz; a22 += mDt * ad.zz

    if mui > T(0):
      template accFluidDiag(jIdx: int32) =
        let j = int(jIdx)
        let muj = f.scratch.rheoMuEff[j]
        let sMu = mui + muj
        if sMu > T(1e-24) and muj > T(0):
          let dx = xi - f.pos[j].x; let dy = yi - f.pos[j].y; let dz = zi - f.pos[j].z
          let r2 = dx * dx + dy * dy + dz * dz
          if r2 < h2 and r2 > T(1e-24):
            let muij = (T(2) * mui * muj) / sMu
            let cij = tenDt * vi * f.scratch.rheoVol[j] * muij * (-mpWPrimeOverR(f.kernel, r2)) / (r2 + eps2)
            a00 += cij * dx * dx; a01 += cij * dx * dy; a02 += cij * dx * dz
            a11 += cij * dy * dy; a12 += cij * dy * dz; a22 += cij * dz * dz

      if useSlab:
        let cnt = int(f.scratch.ffSlab.counts[i])
        let base = i * int(f.scratch.ffSlab.maxSlab)
        let lim = min(cnt, int(f.scratch.ffSlab.maxSlab))
        for k in 0 ..< lim: accFluidDiag(f.scratch.ffSlab.slab[base + k])
        if f.scratch.ffSlab.hasOverflow and cnt > int(f.scratch.ffSlab.maxSlab):
          for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]):
            accFluidDiag(f.scratch.ffSlab.ovIdx[e])
      else:
        for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
          accFluidDiag(f.scratch.ffIdx[e])

      let rDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].rheology else: f.cfg.rheology
      let slip = if rDef.kind == rkNone: T(1.0) else: rDef.boundarySlip
      let muWall = mui * slip

      if hasStatic and muWall > T(0):
        template accStaticDiag(bIdx: int32) =
          let b = int(bIdx)
          let dx = xi - f.staticBoundaryPos[b].x
          let dy = yi - f.staticBoundaryPos[b].y
          let dz = zi - f.staticBoundaryPos[b].z
          let r2 = dx * dx + dy * dy + dz * dz
          if r2 < h2 and r2 > T(1e-24):
            let vb = f.staticBoundaryPsi[b] * invRho0Ref
            let cib = tenDt * vi * vb * muWall * (-mpWPrimeOverR(f.kernel, r2)) / (r2 + eps2)
            a00 += cib * dx * dx; a01 += cib * dx * dy; a02 += cib * dx * dz
            a11 += cib * dy * dy; a12 += cib * dy * dz; a22 += cib * dz * dz
        if useSlab:
          let scnt = int(f.scratch.sbSlab.counts[i])
          let sbase = i * int(f.scratch.sbSlab.maxSlab)
          let slim = min(scnt, int(f.scratch.sbSlab.maxSlab))
          for k in 0 ..< slim: accStaticDiag(f.scratch.sbSlab.slab[sbase + k])
          if f.scratch.sbSlab.hasOverflow and scnt > int(f.scratch.sbSlab.maxSlab):
            for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]):
              accStaticDiag(f.scratch.sbSlab.ovIdx[e])
        else:
          for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
            accStaticDiag(f.scratch.sbIdx[e])

      if dbCount > 0 and muWall > T(0):
        template accDynDiag(bIdx: int32) =
          let b = int(bIdx)
          let kind = c.dbKind[b]
          let own = int(c.dbOwnerIdx[b])
          let sub = int(c.dbSubIdx[b])
          let xb =
            if kind == MpKindSoft:
              let tv = c.softBinds[own].triVerts[sub]
              let bw = c.softBinds[own].baryWeights[sub]
              let oS = softs[own].origin
              (oS + softs[own].localPos[tv[0]]) * bw[0] +
              (oS + softs[own].localPos[tv[1]]) * bw[1] +
              (oS + softs[own].localPos[tv[2]]) * bw[2]
            else:
              c.dbPos[b]
          let dx = xi - xb.x; let dy = yi - xb.y; let dz = zi - xb.z
          let r2 = dx * dx + dy * dy + dz * dz
          if r2 < h2 and r2 > T(1e-24):
            let vb = c.dbPsi[b] * invRho0Ref
            let cib = tenDt * vi * vb * muWall * (-mpWPrimeOverR(f.kernel, r2)) / (r2 + eps2)
            a00 += cib * dx * dx; a01 += cib * dx * dy; a02 += cib * dx * dz
            a11 += cib * dy * dy; a12 += cib * dy * dz; a22 += cib * dz * dz
            let xib = vec3(dx, dy, dz)
            if kind == MpKindRigid:
              if c.rViews[own].isDyn:
                let rb = xb - c.rViews[own].pos
                let t = cross(rb, xib)
                addOuterProductSpatial(c.rA6Buf[own], cib, SpatialVec[T](ang: t, lin: xib))
              else:
                # Frozen kinematic/static rigid body: moves to RHS += K_ib * v_b
                let vbVec = c.dbVel[b]
                let s = cib * dot(vbVec, xib)
                f.scratch.pcgBx[i] += s * dx
                f.scratch.pcgBy[i] += s * dy
                f.scratch.pcgBz[i] += s * dz
            elif kind == MpKindSoft:
              let tv = c.softBinds[own].triVerts[sub]
              let bw = c.softBinds[own].baryWeights[sub]
              for k in 0 ..< 3:
                let vIdx = int(tv[k])
                let bk = bw[k]
                if bk > T(0) and softs[own].invMass[vIdx] > T(0):
                  let cb = cib * bk * bk
                  c.sDiagInv[own][vIdx].xx += cb * dx * dx
                  c.sDiagInv[own][vIdx].xy += cb * dx * dy
                  c.sDiagInv[own][vIdx].xz += cb * dx * dz
                  c.sDiagInv[own][vIdx].yy += cb * dy * dy
                  c.sDiagInv[own][vIdx].yz += cb * dy * dz
                  c.sDiagInv[own][vIdx].zz += cb * dz * dz
            else:
              let xW = arts[own].xWorld[sub]
              let wSp = worldPointWrenchInLink(xW, xb, xib)
              addOuterProductSpatial(c.aDLinkSp[own][sub], cib, wSp)

        if useSlab:
          let dCnt = int(c.dbSlab.counts[i])
          let dBase = i * int(c.dbSlab.maxSlab)
          let dLim = min(dCnt, int(c.dbSlab.maxSlab))
          for dk in 0 ..< dLim: accDynDiag(c.dbSlab.slab[dBase + dk])
          if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
            for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]):
              accDynDiag(c.dbSlab.ovIdx[e])
        else:
          for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]):
            accDynDiag(f.scratch.dbIdx[e])

    f.scratch.rheoDiagInv[i] = invertSymMat3(SymMat3[T](
      xx: a00, xy: a01, xz: a02, yy: a11, yz: a12, zz: a22
    ))

  # Factor solid preconditioners
  for r in 0 ..< nr:
    if c.rViews[r].isDyn:
      c.rChol6[r] = factorSpd6(c.rA6Buf[r])
  for s in 0 ..< ns:
    for v in 0 ..< softs[s].localPos.len:
      if softs[s].invMass[v] > T(0):
        c.sDiagInv[s][v] = invertSymMat3(c.sDiagInv[s][v])
  for a in 0 ..< na:
    let nd = artTotalDof(arts[a])
    if nd == 0:
      c.aUseChol[a] = false
      continue
    if nd <= 32:
      assembleArtCrbaEff(arts[a], c.aDLinkSp[a], c.aIcBuf[a], c.aCrbaA[a])
      if useArtCholesky:
        c.aUseChol[a] = factorDenseCholesky(c.aCrbaA[a], nd, c.aCholL[a])
      else:
        c.aUseChol[a] = false
      for k in 0 ..< nd:
        let dkk = c.aCrbaA[a][k * nd + k]
        c.aDiagInv[a][k] = if dkk > T(1e-24): T(1) / dkk else: T(0)
    else:
      c.aUseChol[a] = false
      # O(L) diagonal fallback for very high DOF articulations
      for k in 0 ..< nd:
        c.aDiagInv[a][k] = T(1)

  # Helper template: coupled SPD matrix-vector product A * (inF, inR, inS, inA) -> (outF, outR, outS, outA)
  template applyMonolithicA(
    inFx, inFy, inFz, outFx, outFy, outFz: untyped;
    inR, outR: untyped;
    inS, outS: untyped;
    inA, outA: untyped
  ) =
    # Zero solid outputs & precompute articulation link velocities
    for r in 0 ..< nr:
      if c.rViews[r].isDyn:
        outR[r] = spatialVec(c.rInertiaWorld[r] * inR[r].ang, inR[r].lin * c.rMass[r])
      else:
        outR[r] = zeroSpatialVec[T]()
    for s in 0 ..< ns:
      for v in 0 ..< softs[s].localPos.len:
        let wv = softs[s].invMass[v]
        outS[s][v] = if wv > T(0): inS[s][v] * (T(1) / wv) else: zeroVec3[T]()
    for a in 0 ..< na:
      let nl = arts[a].links.len
      artForwardVel(arts[a], inA[a], c.aVBuf[a])
      for l in 0 ..< nl:
        c.aFBuf[a][l] = zeroSpatialVec[T]()

    for i in 0 ..< nf:
      let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
      let vi = f.scratch.rheoVol[i]
      let mui = f.scratch.rheoMuEff[i]
      let xi = f.pos[i].x; let yi = f.pos[i].y; let zi = f.pos[i].z
      let uxi = inFx[i]; let uyi = inFy[i]; let uzi = inFz[i]
      let mDiag = if hasDarcy: mi * (T(1) + subDt * f.scratch.darcyAlpha[i]) else: mi
      var ax = mDiag * uxi; var ay = mDiag * uyi; var az = mDiag * uzi
      if hasAnisoDarcy:
        let ad = f.scratch.darcyAlphaTensor[i]
        let mDt = mi * subDt
        let (tx, ty, tz) = mulSymMat3Vec3(ad, uxi, uyi, uzi)
        ax += mDt * tx; ay += mDt * ty; az += mDt * tz

      if mui > T(0):
        template accFluidMv(jIdx: int32) =
          let j = int(jIdx)
          let muj = f.scratch.rheoMuEff[j]
          let sMu = mui + muj
          if sMu > T(1e-24) and muj > T(0):
            let dx = xi - f.pos[j].x; let dy = yi - f.pos[j].y; let dz = zi - f.pos[j].z
            let r2 = dx * dx + dy * dy + dz * dz
            if r2 < h2 and r2 > T(1e-24):
              let muij = (T(2) * mui * muj) / sMu
              let cij = tenDt * vi * f.scratch.rheoVol[j] * muij * (-mpWPrimeOverR(f.kernel, r2)) / (r2 + eps2)
              let duDotX = (uxi - inFx[j]) * dx + (uyi - inFy[j]) * dy + (uzi - inFz[j]) * dz
              let sVal = cij * duDotX
              ax += sVal * dx; ay += sVal * dy; az += sVal * dz

        if useSlab:
          let cnt = int(f.scratch.ffSlab.counts[i])
          let base = i * int(f.scratch.ffSlab.maxSlab)
          let lim = min(cnt, int(f.scratch.ffSlab.maxSlab))
          for k in 0 ..< lim: accFluidMv(f.scratch.ffSlab.slab[base + k])
          if f.scratch.ffSlab.hasOverflow and cnt > int(f.scratch.ffSlab.maxSlab):
            for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]):
              accFluidMv(f.scratch.ffSlab.ovIdx[e])
        else:
          for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
            accFluidMv(f.scratch.ffIdx[e])

        let rDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].rheology else: f.cfg.rheology
        let slip = if rDef.kind == rkNone: T(1.0) else: rDef.boundarySlip
        let muWall = mui * slip

        if hasStatic and muWall > T(0):
          template accStaticMv(bIdx: int32) =
            let b = int(bIdx)
            let dx = xi - f.staticBoundaryPos[b].x
            let dy = yi - f.staticBoundaryPos[b].y
            let dz = zi - f.staticBoundaryPos[b].z
            let r2 = dx * dx + dy * dy + dz * dz
            if r2 < h2 and r2 > T(1e-24):
              let vb = f.staticBoundaryPsi[b] * invRho0Ref
              let cib = tenDt * vi * vb * muWall * (-mpWPrimeOverR(f.kernel, r2)) / (r2 + eps2)
              let sVal = cib * (uxi * dx + uyi * dy + uzi * dz)
              ax += sVal * dx; ay += sVal * dy; az += sVal * dz
          if useSlab:
            let scnt = int(f.scratch.sbSlab.counts[i])
            let sbase = i * int(f.scratch.sbSlab.maxSlab)
            let slim = min(scnt, int(f.scratch.sbSlab.maxSlab))
            for k in 0 ..< slim: accStaticMv(f.scratch.sbSlab.slab[sbase + k])
            if f.scratch.sbSlab.hasOverflow and scnt > int(f.scratch.sbSlab.maxSlab):
              for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]):
                accStaticMv(f.scratch.sbSlab.ovIdx[e])
          else:
            for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
              accStaticMv(f.scratch.sbIdx[e])

        if dbCount > 0 and muWall > T(0):
          template accDynMv(bIdx: int32) =
            let b = int(bIdx)
            let kind = c.dbKind[b]
            let own = int(c.dbOwnerIdx[b])
            let sub = int(c.dbSubIdx[b])
            let xb =
              if kind == MpKindSoft:
                let tv = c.softBinds[own].triVerts[sub]
                let bw = c.softBinds[own].baryWeights[sub]
                let oS = softs[own].origin
                (oS + softs[own].localPos[tv[0]]) * bw[0] +
                (oS + softs[own].localPos[tv[1]]) * bw[1] +
                (oS + softs[own].localPos[tv[2]]) * bw[2]
              else:
                c.dbPos[b]
            let dx = xi - xb.x; let dy = yi - xb.y; let dz = zi - xb.z
            let r2 = dx * dx + dy * dy + dz * dz
            if r2 < h2 and r2 > T(1e-24):
              let vb = c.dbPsi[b] * invRho0Ref
              let cib = tenDt * vi * vb * muWall * (-mpWPrimeOverR(f.kernel, r2)) / (r2 + eps2)
              var vbx = T(0); var vby = T(0); var vbz = T(0)
              if kind == MpKindRigid:
                if c.rViews[own].isDyn:
                  let vbV = inR[own].lin + cross(inR[own].ang, xb - c.rViews[own].pos)
                  vbx = vbV.x; vby = vbV.y; vbz = vbV.z
              elif kind == MpKindSoft:
                let tv = c.softBinds[own].triVerts[sub]
                let bw = c.softBinds[own].baryWeights[sub]
                for k in 0 ..< 3:
                  let vIdx = int(tv[k])
                  if softs[own].invMass[vIdx] > T(0):
                    let bk = bw[k]
                    vbx += inS[own][vIdx].x * bk
                    vby += inS[own][vIdx].y * bk
                    vbz += inS[own][vIdx].z * bk
              else:
                let vbV = linkPointVelocityWorld(arts[own].xWorld[sub], c.aVBuf[own][sub], xb)
                vbx = vbV.x; vby = vbV.y; vbz = vbV.z

              let sVal = cib * ((uxi - vbx) * dx + (uyi - vby) * dy + (uzi - vbz) * dz)
              let fx = sVal * dx; let fy = sVal * dy; let fz = sVal * dz
              ax += fx; ay += fy; az += fz
              # Symmetric reaction on dynamic solid: -f_ib
              if kind == MpKindRigid:
                if c.rViews[own].isDyn:
                  let fSolid = vec3(-fx, -fy, -fz)
                  outR[own].lin = outR[own].lin + fSolid
                  outR[own].ang = outR[own].ang + cross(xb - c.rViews[own].pos, fSolid)
              elif kind == MpKindSoft:
                let tv = c.softBinds[own].triVerts[sub]
                let bw = c.softBinds[own].baryWeights[sub]
                let fSolid = vec3(-fx, -fy, -fz)
                for k in 0 ..< 3:
                  let vIdx = int(tv[k])
                  if softs[own].invMass[vIdx] > T(0) and bw[k] > T(0):
                    outS[own][vIdx] = outS[own][vIdx] + fSolid * bw[k]
              else:
                let xW = arts[own].xWorld[sub]
                let fSolid = vec3(-fx, -fy, -fz)
                c.aFBuf[own][sub] = c.aFBuf[own][sub] + worldPointWrenchInLink(xW, xb, fSolid)

          if useSlab:
            let dCnt = int(c.dbSlab.counts[i])
            let dBase = i * int(c.dbSlab.maxSlab)
            let dLim = min(dCnt, int(c.dbSlab.maxSlab))
            for dk in 0 ..< dLim: accDynMv(c.dbSlab.slab[dBase + dk])
            if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
              for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]):
                accDynMv(c.dbSlab.ovIdx[e])
          else:
            for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]):
              accDynMv(f.scratch.dbIdx[e])

      outFx[i] = ax; outFy[i] = ay; outFz[i] = az

    # Finish articulation O(L) backward pass: outA[a] = M_a * inA[a] + J^T * aFBuf[a]
    for a in 0 ..< na:
      if artTotalDof(arts[a]) > 0:
        artMassMatrixVec(arts[a], inA[a], c.aVBuf[a], c.aFBuf[a], outA[a], addExtraLinkWrench = true)

  template applyPrecond(
    inFx, inFy, inFz, outFx, outFy, outFz: untyped;
    inR, outR: untyped;
    inS, outS: untyped;
    inA, outA: untyped
  ) =
    for i in 0 ..< nf:
      let z = mulSymMat3Vec3(f.scratch.rheoDiagInv[i], inFx[i], inFy[i], inFz[i])
      outFx[i] = z.x; outFy[i] = z.y; outFz[i] = z.z
    for r in 0 ..< nr:
      if c.rViews[r].isDyn:
        outR[r] = solveChol6(c.rChol6[r], inR[r])
      else:
        outR[r] = zeroSpatialVec[T]()
    for s in 0 ..< ns:
      for v in 0 ..< softs[s].localPos.len:
        if softs[s].invMass[v] > T(0):
          let z = mulSymMat3Vec3(c.sDiagInv[s][v], inS[s][v].x, inS[s][v].y, inS[s][v].z)
          outS[s][v] = vec3(z.x, z.y, z.z)
        else:
          outS[s][v] = zeroVec3[T]()
    for a in 0 ..< na:
      let nd = artTotalDof(arts[a])
      if nd > 0:
        if c.aUseChol[a]:
          solveDenseCholesky(c.aCholL[a], nd, inA[a], c.aCholY[a], outA[a])
        else:
          for k in 0 ..< nd: outA[a][k] = inA[a][k] * c.aDiagInv[a][k]

  template monolithicDot(
    ax, ay, az, bx, by, bz: untyped;
    ar, br: untyped;
    sVecA, sVecB: untyped;
    aA, bA: untyped
  ): T =
    var tot = mpDetDot3(ax, ay, az, bx, by, bz, nf, f.scratch.pcgChunkSums, pool)
    for r in 0 ..< nr:
      if c.rViews[r].isDyn:
        tot += dot(ar[r].ang, br[r].ang) + dot(ar[r].lin, br[r].lin)
    for s in 0 ..< ns:
      for v in 0 ..< softs[s].localPos.len:
        if softs[s].invMass[v] > T(0):
          tot += dot(sVecA[s][v], sVecB[s][v])
    for a in 0 ..< na:
      let nd = artTotalDof(arts[a])
      for k in 0 ..< nd:
        tot += aA[a][k] * bA[a][k]
    tot

  # 3. Initial residual r0 = b - A * x0 (warm-started at u^n)
  applyMonolithicA(
    f.scratch.pcgVx, f.scratch.pcgVy, f.scratch.pcgVz,
    f.scratch.pcgApx, f.scratch.pcgApy, f.scratch.pcgApz,
    c.rPcgX, c.rPcgAp, c.sPcgX, c.sPcgAp, c.aPcgX, c.aPcgAp
  )
  for i in 0 ..< nf:
    f.scratch.pcgRx[i] = f.scratch.pcgBx[i] - f.scratch.pcgApx[i]
    f.scratch.pcgRy[i] = f.scratch.pcgBy[i] - f.scratch.pcgApy[i]
    f.scratch.pcgRz[i] = f.scratch.pcgBz[i] - f.scratch.pcgApz[i]
  for r in 0 ..< nr: c.rPcgR[r] = c.rPcgB[r] - c.rPcgAp[r]
  for s in 0 ..< ns:
    for v in 0 ..< softs[s].localPos.len:
      c.sPcgR[s][v] = c.sPcgB[s][v] - c.sPcgAp[s][v]
  for a in 0 ..< na:
    for k in 0 ..< artTotalDof(arts[a]):
      c.aPcgR[a][k] = c.aPcgB[a][k] - c.aPcgAp[a][k]

  let bNorm = sqrt(monolithicDot(
    f.scratch.pcgBx, f.scratch.pcgBy, f.scratch.pcgBz,
    f.scratch.pcgBx, f.scratch.pcgBy, f.scratch.pcgBz,
    c.rPcgB, c.rPcgB, c.sPcgB, c.sPcgB, c.aPcgB, c.aPcgB
  ))
  let rTol = if c.cfg.monolithicViscTol > T(0): c.cfg.monolithicViscTol else: (when T is float32: T(1e-5) else: T(1e-9))
  let tolAbs = rTol * max(bNorm, T(1e-12))

  applyPrecond(
    f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz,
    f.scratch.pcgZx, f.scratch.pcgZy, f.scratch.pcgZz,
    c.rPcgR, c.rPcgZ, c.sPcgR, c.sPcgZ, c.aPcgR, c.aPcgZ
  )
  for i in 0 ..< nf:
    f.scratch.pcgPx[i] = f.scratch.pcgZx[i]
    f.scratch.pcgPy[i] = f.scratch.pcgZy[i]
    f.scratch.pcgPz[i] = f.scratch.pcgZz[i]
  for r in 0 ..< nr: c.rPcgP[r] = c.rPcgZ[r]
  for s in 0 ..< ns:
    for v in 0 ..< softs[s].localPos.len: c.sPcgP[s][v] = c.sPcgZ[s][v]
  for a in 0 ..< na:
    for k in 0 ..< artTotalDof(arts[a]): c.aPcgP[a][k] = c.aPcgZ[a][k]

  var rz = monolithicDot(
    f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz,
    f.scratch.pcgZx, f.scratch.pcgZy, f.scratch.pcgZz,
    c.rPcgR, c.rPcgZ, c.sPcgR, c.sPcgZ, c.aPcgR, c.aPcgZ
  )

  let maxIters = max(1, c.cfg.monolithicViscMaxIters)
  var it = 0
  while it < maxIters:
    let rNorm = sqrt(monolithicDot(
      f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz,
      f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz,
      c.rPcgR, c.rPcgR, c.sPcgR, c.sPcgR, c.aPcgR, c.aPcgR
    ))
    if rNorm <= tolAbs:
      break
    applyMonolithicA(
      f.scratch.pcgPx, f.scratch.pcgPy, f.scratch.pcgPz,
      f.scratch.pcgApx, f.scratch.pcgApy, f.scratch.pcgApz,
      c.rPcgP, c.rPcgAp, c.sPcgP, c.sPcgAp, c.aPcgP, c.aPcgAp
    )
    let pap = monolithicDot(
      f.scratch.pcgPx, f.scratch.pcgPy, f.scratch.pcgPz,
      f.scratch.pcgApx, f.scratch.pcgApy, f.scratch.pcgApz,
      c.rPcgP, c.rPcgAp, c.sPcgP, c.sPcgAp, c.aPcgP, c.aPcgAp
    )
    if pap <= T(1e-30):
      break
    let alpha = rz / pap
    for i in 0 ..< nf:
      f.scratch.pcgVx[i] += alpha * f.scratch.pcgPx[i]
      f.scratch.pcgVy[i] += alpha * f.scratch.pcgPy[i]
      f.scratch.pcgVz[i] += alpha * f.scratch.pcgPz[i]
      f.scratch.pcgRx[i] -= alpha * f.scratch.pcgApx[i]
      f.scratch.pcgRy[i] -= alpha * f.scratch.pcgApy[i]
      f.scratch.pcgRz[i] -= alpha * f.scratch.pcgApz[i]
    for r in 0 ..< nr:
      if c.rViews[r].isDyn:
        c.rPcgX[r] = c.rPcgX[r] + c.rPcgP[r] * alpha
        c.rPcgR[r] = c.rPcgR[r] - c.rPcgAp[r] * alpha
    for s in 0 ..< ns:
      for v in 0 ..< softs[s].localPos.len:
        if softs[s].invMass[v] > T(0):
          c.sPcgX[s][v] = c.sPcgX[s][v] + c.sPcgP[s][v] * alpha
          c.sPcgR[s][v] = c.sPcgR[s][v] - c.sPcgAp[s][v] * alpha
    for a in 0 ..< na:
      for k in 0 ..< artTotalDof(arts[a]):
        c.aPcgX[a][k] += alpha * c.aPcgP[a][k]
        c.aPcgR[a][k] -= alpha * c.aPcgAp[a][k]

    applyPrecond(
      f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz,
      f.scratch.pcgZx, f.scratch.pcgZy, f.scratch.pcgZz,
      c.rPcgR, c.rPcgZ, c.sPcgR, c.sPcgZ, c.aPcgR, c.aPcgZ
    )
    let rzNew = monolithicDot(
      f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz,
      f.scratch.pcgZx, f.scratch.pcgZy, f.scratch.pcgZz,
      c.rPcgR, c.rPcgZ, c.sPcgR, c.sPcgZ, c.aPcgR, c.aPcgZ
    )
    if abs(rz) <= T(1e-30):
      inc it
      break
    let beta = rzNew / rz
    for i in 0 ..< nf:
      f.scratch.pcgPx[i] = f.scratch.pcgZx[i] + beta * f.scratch.pcgPx[i]
      f.scratch.pcgPy[i] = f.scratch.pcgZy[i] + beta * f.scratch.pcgPy[i]
      f.scratch.pcgPz[i] = f.scratch.pcgZz[i] + beta * f.scratch.pcgPz[i]
    for r in 0 ..< nr:
      if c.rViews[r].isDyn:
        c.rPcgP[r] = c.rPcgZ[r] + c.rPcgP[r] * beta
    for s in 0 ..< ns:
      for v in 0 ..< softs[s].localPos.len:
        if softs[s].invMass[v] > T(0):
          c.sPcgP[s][v] = c.sPcgZ[s][v] + c.sPcgP[s][v] * beta
    for a in 0 ..< na:
      for k in 0 ..< artTotalDof(arts[a]):
        c.aPcgP[a][k] = c.aPcgZ[a][k] + beta * c.aPcgP[a][k]
    rz = rzNew
    inc it

  # 4. Commit converged velocities to fluid, rigid, soft, and articulation states
  for i in 0 ..< nf:
    f.vel[i] = vec3(f.scratch.pcgVx[i], f.scratch.pcgVy[i], f.scratch.pcgVz[i])
  for r in 0 ..< nr:
    if c.rViews[r].isDyn:
      let dIdx = int(c.rDenseIdx[r])
      w.arena.states[dIdx].angVel = c.rPcgX[r].ang
      w.arena.states[dIdx].linVel = c.rPcgX[r].lin
      w.wakeBody(c.rigidBinds[r].handle)
  for s in 0 ..< ns:
    for v in 0 ..< softs[s].localPos.len:
      if softs[s].invMass[v] > T(0):
        softs[s].vel[v] = c.sPcgX[s][v]
  for a in 0 ..< na:
    let baseOff = if arts[a].floatingBase: 6 else: 0
    if arts[a].floatingBase:
      arts[a].baseVel = spatialVec(
        vec3(c.aPcgX[a][0], c.aPcgX[a][1], c.aPcgX[a][2]),
        vec3(c.aPcgX[a][3], c.aPcgX[a][4], c.aPcgX[a][5]),
      )
    for k in 0 ..< arts[a].nV:
      arts[a].dq[k] = c.aPcgX[a][baseOff + k]
  it

proc applyDynamicBoundaryGranularFriction*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: var PbfFluidSystem[T];
  softs: var openArray[SoftBody[T]];
  arts: openArray[Articulation[T]];
  subDt: T;
  dbCount: int;
  useSlab: bool;
) =
  ## Dynamic-boundary Macklin et al. (2014) Eq. (23)-(24) hard-sphere granular contact +
  ## static/kinetic Coulomb friction with Eq. (11) 1/nContacts Jacobi averaging and
  ## exact equal-and-opposite solid impulses (-m_i * dp_ib / subDt).
  if not c.cfg.enableDynamicBoundaryGranular or not f.cfg.granular.enabled or dbCount == 0:
    return
  let nf = f.pos.len
  if nf == 0 or subDt <= T(0): return
  if c.granDbCount.len < nf:
    c.granDbCount.setLen(nf)
    c.granDbDp.setLen(nf)

  let dGrain = if f.cfg.granular.grainDiameter > T(0): f.cfg.granular.grainDiameter else: f.cfg.particleSpacing
  let d2 = dGrain * dGrain
  let muS = max(T(0), f.cfg.granular.muStatic)
  let muK = max(T(0), min(f.cfg.granular.muKinetic, muS))
  let invSubDt = T(1) / subDt
  let nIters = max(1, f.cfg.granular.iterations)

  for iter in 0 ..< nIters:
    # Pass 1: count active dynamic-boundary contacts per fluid particle i
    for i in 0 ..< nf:
      let xi = if useSlab: f.scratch.predX[i] else: f.scratch.pred[i].x
      let yi = if useSlab: f.scratch.predY[i] else: f.scratch.pred[i].y
      let zi = if useSlab: f.scratch.predZ[i] else: f.scratch.pred[i].z
      var cnt = 0'i32
      template countB(bIdx: int32) =
        let xb = c.dbPos[bIdx]
        let dx = xi - xb.x; let dy = yi - xb.y; let dz = zi - xb.z
        let r2 = dx * dx + dy * dy + dz * dz
        if r2 > T(1e-20) and r2 < d2: inc cnt
      if useSlab:
        let dCnt = int(c.dbSlab.counts[i])
        let dBase = i * int(c.dbSlab.maxSlab)
        let dLim = min(dCnt, int(c.dbSlab.maxSlab))
        for dk in 0 ..< dLim: countB(c.dbSlab.slab[dBase + dk])
        if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
          for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): countB(c.dbSlab.ovIdx[e])
      else:
        for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): countB(f.scratch.dbIdx[e])
      c.granDbCount[i] = cnt
      c.granDbDp[i] = zeroVec3[T]()

    # Pass 2: canonical ascending-i Coulomb solve with 1/nContacts & exact Newton 3rd law
    for i in 0 ..< nf:
      let nC = c.granDbCount[i]
      if nC == 0: continue
      let invNc = T(1) / T(nC)
      let xi = if useSlab: f.scratch.predX[i] else: f.scratch.pred[i].x
      let yi = if useSlab: f.scratch.predY[i] else: f.scratch.pred[i].y
      let zi = if useSlab: f.scratch.predZ[i] else: f.scratch.pred[i].z
      let p0 = f.pos[i]
      let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
      let wI = if f.isMultiphase: f.pInvMass[i] else: f.invParticleMass
      let dxi0 = xi - p0.x; let dyi0 = yi - p0.y; let dzi0 = zi - p0.z

      template solveB(bIdx: int32) =
        let b = int(bIdx)
        let xb = c.dbPos[b]
        let dx = xi - xb.x; let dy = yi - xb.y; let dz = zi - xb.z
        let r2 = dx * dx + dy * dy + dz * dz
        if r2 > T(1e-20) and r2 < d2:
          let r = sqrt(r2)
          let nHat = vec3(dx / r, dy / r, dz / r)
          let kind = c.dbKind[b]
          let own = int(c.dbOwnerIdx[b])
          let sub = int(c.dbSubIdx[b])
          var wSolid = T(0)
          if kind == MpKindRigid:
            if c.rViews[own].isDyn:
              let rn = cross(xb - c.rViews[own].pos, nHat)
              wSolid = c.rViews[own].invMass + dot(rn, c.rViews[own].invInertiaWorld * rn)
          elif kind == MpKindSoft:
            let tv = c.softBinds[own].triVerts[sub]
            let bw = c.softBinds[own].baryWeights[sub]
            for k in 0 ..< 3: wSolid += softs[own].invMass[tv[k]] * bw[k] * bw[k]
          else:
            let wE = worldPointWrenchInLink(arts[own].xWorld[sub], xb, nHat)
            wSolid = quadFormMat6(c.artKDiag[own][sub], wE)

          let dispB = c.dbVel[b] * subDt
          let res = evalMacklinGranularPair(
            dx, dy, dz,
            dxi0 - dispB.x, dyi0 - dispB.y, dzi0 - dispB.z,
            dGrain, wI, wSolid, muS, muK
          )
          if res.hasContact:
            let dpF = vec3(res.dpIx * invNc, res.dpIy * invNc, res.dpIz * invNc)
            c.granDbDp[i] = c.granDbDp[i] + dpF
            let impSolid = dpF * (-mi * invSubDt)
            if kind == MpKindRigid:
              if c.rViews[own].isDyn:
                c.rLinImp[own] = c.rLinImp[own] + impSolid
                c.rAngImp[own] = c.rAngImp[own] + cross(xb - c.rViews[own].pos, impSolid)
                c.rTouched[own] = true
            elif kind == MpKindSoft:
              let tv = c.softBinds[own].triVerts[sub]
              let bw = c.softBinds[own].baryWeights[sub]
              for k in 0 ..< 3:
                let vIdx = tv[k]
                let wv = softs[own].invMass[vIdx]
                if wv > T(0) and bw[k] > T(0):
                  softs[own].vel[vIdx] = softs[own].vel[vIdx] + impSolid * (bw[k] * wv)
            else:
              let xW = arts[own].xWorld[sub]
              c.artLinkImp[own][sub] = c.artLinkImp[own][sub] + worldPointWrenchInLink(xW, xb, impSolid)

      if useSlab:
        let dCnt = int(c.dbSlab.counts[i])
        let dBase = i * int(c.dbSlab.maxSlab)
        let dLim = min(dCnt, int(c.dbSlab.maxSlab))
        for dk in 0 ..< dLim: solveB(c.dbSlab.slab[dBase + dk])
        if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
          for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): solveB(c.dbSlab.ovIdx[e])
      else:
        for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): solveB(f.scratch.dbIdx[e])

    for i in 0 ..< nf:
      if c.granDbCount[i] > 0:
        if useSlab:
          f.scratch.predX[i] += c.granDbDp[i].x
          f.scratch.predY[i] += c.granDbDp[i].y
          f.scratch.predZ[i] += c.granDbDp[i].z
        else:
          f.scratch.pred[i] = f.scratch.pred[i] + c.granDbDp[i]

func solidThermalKeyLess[T: SomeFloat](a, b: SolidThermalEdge[T]): bool {.inline.} =
  if a.kindA != b.kindA: return a.kindA < b.kindA
  if a.ownA != b.ownA: return a.ownA < b.ownA
  if a.subA != b.subA: return a.subA < b.subA
  if a.kindB != b.kindB: return a.kindB < b.kindB
  if a.ownB != b.ownB: return a.ownB < b.ownB
  a.subB < b.subB

func solidThermalSamePair[T: SomeFloat](a, b: SolidThermalEdge[T]): bool {.inline.} =
  a.kindA == b.kindA and a.ownA == b.ownA and a.subA == b.subA and
    a.kindB == b.kindB and a.ownB == b.ownB and a.subB == b.subB

func effectiveEffusivity[T: SomeFloat](st: SolidThermalState[T]): T {.inline.} =
  if st.thermalEffusivity > T(0): st.thermalEffusivity
  elif st.conductivity > T(0) and st.volumetricHeatCapacity > T(0):
    sqrt(st.conductivity * st.volumetricHeatCapacity)
  else: T(0)

proc addSolidThermalEdge[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  kindA: uint8; ownA, subA: int32; kindB: uint8; ownB, subB: int32;
  forceN: T; frictionEnergyJ: T = T(0); sweepSpeedA: T = T(0); sweepSpeedB: T = T(0);
  muEff: T = T(0)
) =
  var e = SolidThermalEdge[T](
    kindA: kindA, ownA: ownA, subA: subA,
    kindB: kindB, ownB: ownB, subB: subB,
    forceN: forceN, frictionEnergyJ: frictionEnergyJ,
    sweepSpeedA: sweepSpeedA, sweepSpeedB: sweepSpeedB,
    muEff: muEff,
  )
  let doSwap = (kindB < kindA) or (kindB == kindA and (ownB < ownA or (ownB == ownA and subB < subA)))
  if doSwap:
    e = SolidThermalEdge[T](
      kindA: kindB, ownA: ownB, subA: subB,
      kindB: kindA, ownB: ownA, subB: subA,
      forceN: forceN, frictionEnergyJ: frictionEnergyJ,
      sweepSpeedA: sweepSpeedB, sweepSpeedB: sweepSpeedA,
      muEff: muEff,
    )
  c.solidThermalEdges.add(e)

proc solidThermalProps[T: SomeFloat](
  c: MultiPhysicsCoupler[T]; kind: uint8; own, sub: int32
): tuple[enabled: bool, k, temp, cap, qs, eff: T] =
  let o = int(own)
  if kind == MpKindRigid:
    if o < c.rigidThermal.len:
      let st = c.rigidThermal[o]
      return (st.enabled, st.conductivity, st.temp, st.heatCapacity, st.heatSourceW, effectiveEffusivity(st))
  elif kind == MpKindSoft:
    if o < c.softThermal.len:
      let st = c.softThermal[o]
      return (st.enabled, st.conductivity, st.temp, st.heatCapacity, st.heatSourceW, effectiveEffusivity(st))
  else:
    let l = int(sub)
    if o < c.artLinkThermal.len and l < c.artLinkThermal[o].len:
      let st = c.artLinkThermal[o][l]
      return (st.enabled, st.conductivity, st.temp, st.heatCapacity, st.heatSourceW, effectiveEffusivity(st))
  (false, T(0), T(0), T(0), T(0), T(0))

proc solidThermalNodeOf[T: SomeFloat](c: MultiPhysicsCoupler[T]; kind: uint8; own, sub: int32): int32 =
  let o = int(own)
  if kind == MpKindRigid:
    if o < c.thermRigidNodeIdx.len: return c.thermRigidNodeIdx[o]
  elif kind == MpKindSoft:
    if o < c.thermSoftNodeIdx.len: return c.thermSoftNodeIdx[o]
  else:
    let l = int(sub)
    if o < c.thermArtNodeIdx.len and l < c.thermArtNodeIdx[o].len: return c.thermArtNodeIdx[o][l]
  -1'i32

proc gatherSolidThermalEdges*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; w: PhysicsWorld[T]; subDt: T
) =
  ## Slice 24: gathers solid-solid mechanical contacts from all 4 paths (Rigid-Rigid via w.cache.prev,
  ## Rigid-Soft via c.srContacts, Rigid-Art via c.raContacts, Soft-Art via c.saContacts), converts
  ## normal impulses to pair normal forces, canonically sorts and merges by unique solid pair.
  c.solidThermalEdges.setLen(0)
  if subDt <= T(0): return
  let nr = c.rigidBinds.len
  # dense -> rigid bind map
  let nDense = w.arena.len
  if c.denseToRigidBind.len < nDense: c.denseToRigidBind.setLen(nDense)
  for d in 0 ..< nDense: c.denseToRigidBind[d] = -1'i32
  for r in 0 ..< nr:
    let d = w.arena.denseIndex(c.rigidBinds[r].handle)
    if d >= 0 and d < nDense: c.denseToRigidBind[d] = int32(r)

  template bindOfDense(d: int): int =
    (if d >= 0 and d < c.denseToRigidBind.len: int(c.denseToRigidBind[d]) else: -1)

  # Rigid-Rigid: read from w.scratch.contacts (persists across all substeps, Trap 6)
  let hRigid = subDt / T(max(1, w.cfg.substeps))
  for cc in w.scratch.contacts:
    let ia = int(cc.bodyA)
    let ib = int(cc.bodyB)
    let rA = bindOfDense(ia)
    let rB = bindOfDense(ib)
    if rA < 0 or rB < 0 or rA == rB: continue
    var jSum = T(0)
    var vA = T(0); var vB = T(0)
    let stA = w.arena.states[ia]
    let stB = w.arena.states[ib]
    for pi in 0 ..< cc.count:
      jSum += cc.points[pi].normalImpulse
      let vpA = stA.linVel + cross(stA.angVel, cc.points[pi].rA)
      let vpB = stB.linVel + cross(stB.angVel, cc.points[pi].rB)
      let sA = length(vpA - cc.normal * dot(vpA, cc.normal))
      let sB = length(vpB - cc.normal * dot(vpB, cc.normal))
      if sA > vA: vA = sA
      if sB > vB: vB = sB
    if jSum > T(0) or cc.frictionEnergyJ != T(0):
      c.addSolidThermalEdge(
        MpKindRigid, int32(rA), 0'i32, MpKindRigid, int32(rB), 0'i32,
        jSum / hRigid, cc.frictionEnergyJ, vA, vB, cc.friction
      )

  # Rigid-Soft
  for sc in c.srContacts:
    let rB = bindOfDense(int(sc.rigidDense))
    if rB < 0 or (sc.impulse <= T(0) and sc.frictionEnergyJ == T(0)): continue
    c.addSolidThermalEdge(
      MpKindSoft, sc.softIdx, 0'i32, MpKindRigid, int32(rB), 0'i32,
      sc.impulse / subDt, sc.frictionEnergyJ, sc.sweepSpeedA, sc.sweepSpeedB, sc.muEff
    )

  # Rigid-Art
  for rc in c.raContacts:
    if rc.jnAcc <= T(0) and rc.frictionEnergyJ == T(0): continue
    c.addSolidThermalEdge(
      MpKindRigid, rc.rBindIdx, 0'i32, MpKindArt, rc.artIdx, rc.linkIdx,
      rc.jnAcc / subDt, rc.frictionEnergyJ, rc.sweepSpeedA, rc.sweepSpeedB, rc.fric
    )

  # Soft-Art
  for sc in c.saContacts:
    if sc.jnAcc <= T(0) and sc.frictionEnergyJ == T(0): continue
    c.addSolidThermalEdge(
      MpKindSoft, sc.softIdx, 0'i32, MpKindArt, sc.artIdx, sc.linkIdx,
      sc.jnAcc / subDt, sc.frictionEnergyJ, sc.sweepSpeedA, sc.sweepSpeedB, sc.fric
    )

  # Zero-alloc insertion sort by canonical pair key
  for ii in 1 ..< c.solidThermalEdges.len:
    let key = c.solidThermalEdges[ii]
    var jj = ii - 1
    while jj >= 0 and solidThermalKeyLess(key, c.solidThermalEdges[jj]):
      c.solidThermalEdges[jj + 1] = c.solidThermalEdges[jj]
      dec jj
    c.solidThermalEdges[jj + 1] = key

  # Merge identical pairs: sum forces, signed frictionEnergyJ, energy-weighted sweep speeds
  var wIdx = 0
  for rd in 0 ..< c.solidThermalEdges.len:
    if wIdx > 0 and solidThermalSamePair(c.solidThermalEdges[wIdx - 1], c.solidThermalEdges[rd]):
      let prev = c.solidThermalEdges[wIdx - 1]
      let cur = c.solidThermalEdges[rd]
      let w0 = max(T(0), prev.frictionEnergyJ)
      let w1 = max(T(0), cur.frictionEnergyJ)
      let wSum = w0 + w1
      c.solidThermalEdges[wIdx - 1].forceN = prev.forceN + cur.forceN
      c.solidThermalEdges[wIdx - 1].frictionEnergyJ = prev.frictionEnergyJ + cur.frictionEnergyJ
      if wSum > T(1e-24):
        c.solidThermalEdges[wIdx - 1].sweepSpeedA = (w0 * prev.sweepSpeedA + w1 * cur.sweepSpeedA) / wSum
        c.solidThermalEdges[wIdx - 1].sweepSpeedB = (w0 * prev.sweepSpeedB + w1 * cur.sweepSpeedB) / wSum
        c.solidThermalEdges[wIdx - 1].muEff = (w0 * prev.muEff + w1 * cur.muEff) / wSum
      else:
        c.solidThermalEdges[wIdx - 1].sweepSpeedA = max(prev.sweepSpeedA, cur.sweepSpeedA)
        c.solidThermalEdges[wIdx - 1].sweepSpeedB = max(prev.sweepSpeedB, cur.sweepSpeedB)
        c.solidThermalEdges[wIdx - 1].muEff = max(prev.muEff, cur.muEff)
    else:
      if wIdx != rd: c.solidThermalEdges[wIdx] = c.solidThermalEdges[rd]
      inc wIdx
  c.solidThermalEdges.setLen(wIdx)

  # Clamp net pair frictionEnergyJ once per unique pair & resolve nodes/props/conductance
  for ei in 0 ..< c.solidThermalEdges.len:
    var e = c.solidThermalEdges[ei]
    e.frictionEnergyJ = max(T(0), e.frictionEnergyJ)
    let pA = solidThermalProps(c, e.kindA, e.ownA, e.subA)
    let pB = solidThermalProps(c, e.kindB, e.ownB, e.subB)
    e.nodeA = if pA.enabled and pA.cap > T(0): solidThermalNodeOf(c, e.kindA, e.ownA, e.subA) else: -1'i32
    e.nodeB = if pB.enabled and pB.cap > T(0): solidThermalNodeOf(c, e.kindB, e.ownB, e.subB) else: -1'i32
    e.kA = pA.k; e.kB = pB.k
    e.eA = pA.eff; e.eB = pB.eff
    e.tA = pA.temp; e.tB = pB.temp
    if c.cfg.enableSolidContactConduction and pA.enabled and pB.enabled:
      e.conductance = evalSolidContactConductance(c.cfg.solidContactThermal, pA.k, pB.k, e.forceN)
    else:
      e.conductance = T(0)
    c.solidThermalEdges[ei] = e
    # Slice 26 (Trap 7): Zero-double-count passive Archard wear telemetry via Q_fric / mu_eff
    const wearEps = when T is float32: T(1e-12) else: T(1e-24)
    if e.frictionEnergyJ > wearEps and e.muEff > T(1e-12):
      let fnSlip = e.frictionEnergyJ / e.muEff
      template accumWear(kind: uint8; own, sub: int32) =
        let o = int(own)
        if kind == MpKindRigid:
          if o >= 0 and o < c.rigidThermal.len and c.rigidThermal[o].wearCoeff > T(0) and c.rigidThermal[o].hardness0 > T(0):
            let phiW = evalStiffnessScale(c.rigidThermal[o].softeningModel, c.rigidThermal[o].temp)
            c.rigidThermal[o].wearVolume += evalArchardWearVolume(c.rigidThermal[o].wearCoeff, fnSlip, c.rigidThermal[o].hardness0, phiW)
        elif kind == MpKindSoft:
          if o >= 0 and o < c.softThermal.len and c.softThermal[o].wearCoeff > T(0) and c.softThermal[o].hardness0 > T(0):
            let phiW = evalStiffnessScale(c.softThermal[o].softeningModel, c.softThermal[o].temp)
            c.softThermal[o].wearVolume += evalArchardWearVolume(c.softThermal[o].wearCoeff, fnSlip, c.softThermal[o].hardness0, phiW)
        else:
          let l = int(sub)
          if o >= 0 and o < c.artLinkThermal.len and l >= 0 and l < c.artLinkThermal[o].len and
             c.artLinkThermal[o][l].wearCoeff > T(0) and c.artLinkThermal[o][l].hardness0 > T(0):
            let phiW = evalStiffnessScale(c.artLinkThermal[o][l].softeningModel, c.artLinkThermal[o][l].temp)
            c.artLinkThermal[o][l].wearVolume += evalArchardWearVolume(c.artLinkThermal[o][l].wearCoeff, fnSlip, c.artLinkThermal[o][l].hardness0, phiW)
      accumWear(e.kindA, e.ownA, e.subA)
      accumWear(e.kindB, e.ownB, e.subB)

proc applyCoupledThermalImplicitPcg*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: var PbfFluidSystem[T];
  subDt: T;
  dbCount: int;
  useSlab: bool;
  pool: ptr ForkJoinPool;
): int =
  ## Two-way coupled fluid-solid Cleary-Monaghan (1999) dT-PCG + Voller-Prakash (1987)
  ## conservative Newton-Picard latent-heat enthalpy PCG.
  ## Finite heatCapacity > 0 solids enter the SPD system as dynamic thermal DOFs
  ## conserving E_th = sum(m_i H_i) + sum(C_s T_s) to machine precision;
  ## heatCapacity <= 0 solids act as isothermal Dirichlet boundaries.
  let nfRaw = f.pos.len
  let fluidThermal = nfRaw > 0 and f.hasActiveThermal()
  let hasFricHeat = c.cfg.enableSolidThermalCoupling and c.cfg.frictionHeating.kind != fhpNone
  let hasFluidRad = c.cfg.enableSolidThermalCoupling and c.fluidRadActive
  let hasBoiling = nfRaw > 0 and f.hasActiveBoiling()
  let hasCond = nfRaw > 0 and f.hasActiveCondensation()
  let ncgActive = nfRaw > 0 and f.hasActiveNcg()
  if ncgActive and f.gasFrac.len != nfRaw:
    let oldN = f.gasFrac.len
    f.gasFrac.setLen(nfRaw)
    for i in oldN ..< nfRaw: f.gasFrac[i] = T(0)
  let hasVaporOpt = nfRaw > 0 and f.hasActiveVaporOptical()
  let hasCombHeat = nfRaw > 0 and (f.hasActiveSoot() or f.hasActiveTwoStepCombustion() or f.hasActiveWallSootOxidation()) and f.combHeatJ.len == nfRaw
  let hasWallSootThermal = nfRaw > 0 and f.hasActiveWallSootThermal() and f.sbFoulVol.len == f.staticBoundaryPos.len and f.sbFoulVol.len > 0
  let hasP1Coupled = nfRaw > 0 and (f.hasActiveP1Diffusion() or hasVaporOpt)
  let hasSolidRad = (c.cfg.enableSolidThermalCoupling and c.hasAnySolidRadiation()) or hasFluidRad
  let hasSoftSoften = c.cfg.enableSolidThermalCoupling and c.hasAnySoftThermoelastic()
  let solidDry = c.cfg.enableSolidThermalCoupling and
    (c.cfg.enableSolidContactConduction or hasFricHeat or hasSolidRad or hasSoftSoften or c.hasAnyEnabledSolidThermal())
  if subDt <= T(0):
    return 0
  if not fluidThermal:
    # Slice 24/25/26/27 dry mode (nf == 0 or fluid thermal inactive): solid-only monolithic solve
    if not solidDry:
      return 0
  elif not c.cfg.enableSolidThermalCoupling or (dbCount == 0 and not (c.cfg.enableSolidContactConduction or hasFricHeat or hasSolidRad or hasSoftSoften)):
    return applyThermalImplicitPcg(f, subDt, useSlab, pool)
  let nf = if fluidThermal: nfRaw else: 0
  let useContactEdges = c.cfg.enableSolidThermalCoupling and
    ((c.cfg.enableSolidContactConduction and c.cfg.solidContactThermal.kind != tccNone) or hasFricHeat)

  if nf > 0 and (f.temp.len != nf or f.enthalpy.len != nf or f.liquidFrac.len != nf):
    let tDef = if f.isMultiphase and f.phases.len > 0: f.phases[0].thermal.tRef else: f.cfg.thermal.tRef
    f.initThermalState(tDef)
  let nc = (nf + 63) div 64
  if nf > 0 and (f.scratch.thermB.len < nf or f.scratch.pcgChunkSums.len < nc):
    f.ensureThermalScratch(nf)

  # Map enabled dynamic solid thermal nodes (heatCapacity > 0) to 0 ..< nNodes
  let nr = c.rigidBinds.len
  let ns = c.softBinds.len
  let na = c.artBinds.len
  if c.thermRigidNodeIdx.len < nr: c.thermRigidNodeIdx.setLen(nr)
  if c.thermSoftNodeIdx.len < ns: c.thermSoftNodeIdx.setLen(ns)
  if c.thermArtNodeIdx.len < na: c.thermArtNodeIdx.setLen(na)
  c.thermSolidKind.setLen(0); c.thermSolidOwn.setLen(0); c.thermSolidSub.setLen(0)

  for r in 0 ..< nr:
    if r < c.rigidThermal.len and c.rigidThermal[r].enabled and c.rigidThermal[r].heatCapacity > T(0):
      c.thermRigidNodeIdx[r] = int32(c.thermSolidKind.len)
      c.thermSolidKind.add(MpKindRigid); c.thermSolidOwn.add(int32(r)); c.thermSolidSub.add(0'i32)
    else:
      c.thermRigidNodeIdx[r] = -1'i32
  for s in 0 ..< ns:
    if s < c.softThermal.len and c.softThermal[s].enabled and c.softThermal[s].heatCapacity > T(0):
      c.thermSoftNodeIdx[s] = int32(c.thermSolidKind.len)
      c.thermSolidKind.add(MpKindSoft); c.thermSolidOwn.add(int32(s)); c.thermSolidSub.add(0'i32)
    else:
      c.thermSoftNodeIdx[s] = -1'i32
  for a in 0 ..< na:
    let nl = c.artBinds[a].links.len
    if c.thermArtNodeIdx[a].len < nl: c.thermArtNodeIdx[a].setLen(nl)
    for l in 0 ..< nl:
      if a < c.artLinkThermal.len and l < c.artLinkThermal[a].len and
         c.artLinkThermal[a][l].enabled and c.artLinkThermal[a][l].heatCapacity > T(0):
        c.thermArtNodeIdx[a][l] = int32(c.thermSolidKind.len)
        c.thermSolidKind.add(MpKindArt); c.thermSolidOwn.add(int32(a)); c.thermSolidSub.add(int32(l))
      else:
        c.thermArtNodeIdx[a][l] = -1'i32

  let nNodes = c.thermSolidKind.len
  if c.thermSolidB.len < nNodes:
    c.thermSolidB.setLen(nNodes); c.thermSolidDiag.setLen(nNodes)
    c.thermSolidDt.setLen(nNodes); c.thermSolidR.setLen(nNodes)
    c.thermSolidZ.setLen(nNodes); c.thermSolidP.setLen(nNodes)
    c.thermSolidAp.setLen(nNodes); c.thermSolidTStar.setLen(nNodes)
    c.thermSolidT0.setLen(nNodes); c.thermSolidC.setLen(nNodes)
    c.thermSolidSoftW0.setLen(nNodes); c.thermSolidPhi0.setLen(nNodes)
    c.thermSolidBaseDiag.setLen(nNodes)
  if c.thermSolidHelmholtz.len < nNodes:
    c.thermSolidHelmholtz.setLen(nNodes)
    c.thermSolidPrevUel.setLen(nNodes)
    c.thermSolidPrevUcomp.setLen(nNodes)
    c.thermSolidMechWork.setLen(nNodes)

  var hasSoftEnthalpy = false
  for idx in 0 ..< nNodes:
    let kind = c.thermSolidKind[idx]
    let own = int(c.thermSolidOwn[idx])
    let sub = int(c.thermSolidSub[idx])
    let st =
      if kind == MpKindRigid: c.rigidThermal[own]
      elif kind == MpKindSoft: c.softThermal[own]
      else: c.artLinkThermal[own][sub]
    c.thermSolidT0[idx] = st.temp
    c.thermSolidTStar[idx] = st.temp
    c.thermSolidC[idx] = st.heatCapacity
    c.thermSolidHelmholtz[idx] = false
    c.thermSolidPrevUel[idx] = 0.0
    c.thermSolidPrevUcomp[idx] = 0.0
    c.thermSolidMechWork[idx] = 0.0
    if kind == MpKindSoft and st.thermoMode == thmHelmholtzThermoelastic and
       own < c.softStrainCurr.len and own < c.softMu0.len and c.softStrainCurr[own].totalVol > 0.0:
      c.thermSolidHelmholtz[idx] = true
      c.thermSolidSoftW0[idx] = T(0)
      c.thermSolidPhi0[idx] = T(1)
      let t0f = float64(st.temp)
      let phi0 = float64(evalStiffnessScale(st.softeningModel, st.temp))
      let dPhi0 = float64(evalStiffnessDeriv(st.softeningModel, st.temp))
      let d2Phi0 = float64(evalStiffnessDeriv2(st.softeningModel, st.temp))
      let mu0 = c.softMu0[own]; let lam0 = c.softLam0[own]
      let sumPrev = if own < c.softStrainPrev.len and own < c.softStrainPrevValid.len and c.softStrainPrevValid[own]: c.softStrainPrev[own] else: c.softStrainCurr[own]
      let evPrev = evalSnhThermoO1(sumPrev, mu0, lam0, t0f, phi0, dPhi0, d2Phi0, st.expansionModel, st.useMayerComp)
      let evCurr0 = evalSnhThermoO1(c.softStrainCurr[own], mu0, lam0, t0f, phi0, dPhi0, d2Phi0, st.expansionModel, st.useMayerComp)
      c.thermSolidPrevUel[idx] = evPrev.uEl
      c.thermSolidPrevUcomp[idx] = evPrev.uComp
      c.thermSolidMechWork[idx] = evCurr0.eEl - evPrev.eEl
      hasSoftEnthalpy = true
    elif kind == MpKindSoft and st.softeningModel.kind != tsmNone and own < c.softRefStrainEnergy.len and c.softRefStrainEnergy[own] > T(0):
      c.thermSolidSoftW0[idx] = c.softRefStrainEnergy[own]
      c.thermSolidPhi0[idx] = evalStiffnessScale(st.softeningModel, st.temp)
      hasSoftEnthalpy = true
    else:
      c.thermSolidSoftW0[idx] = T(0)
      c.thermSolidPhi0[idx] = T(1)

  # Resolve node indices on solidThermalEdges (handles step 0 cleanly) and solidRadiativeEdges
  if useContactEdges:
    for ei in 0 ..< c.solidThermalEdges.len:
      let e = c.solidThermalEdges[ei]
      let pA = solidThermalProps(c, e.kindA, e.ownA, e.subA)
      let pB = solidThermalProps(c, e.kindB, e.ownB, e.subB)
      c.solidThermalEdges[ei].nodeA = if pA.enabled and pA.cap > T(0): solidThermalNodeOf(c, e.kindA, e.ownA, e.subA) else: -1'i32
      c.solidThermalEdges[ei].nodeB = if pB.enabled and pB.cap > T(0): solidThermalNodeOf(c, e.kindB, e.ownB, e.subB) else: -1'i32
  if hasSolidRad:
    let nRad = c.solidRadiativeEdges.len
    if c.thermRadEdgeDtG.len < nRad:
      c.thermRadEdgeDtG.setLen(nRad)
    for ei in 0 ..< nRad:
      let e = c.solidRadiativeEdges[ei]
      let pA = solidThermalProps(c, e.kindA, e.ownA, e.subA)
      let pB = solidThermalProps(c, e.kindB, e.ownB, e.subB)
      c.solidRadiativeEdges[ei].nodeA = if pA.enabled and pA.cap > T(0): solidThermalNodeOf(c, e.kindA, e.ownA, e.subA) else: -1'i32
      c.solidRadiativeEdges[ei].nodeB = if pB.enabled and pB.cap > T(0): solidThermalNodeOf(c, e.kindB, e.ownB, e.subB) else: -1'i32
      c.solidRadiativeEdges[ei].tA = pA.temp
      c.solidRadiativeEdges[ei].tB = pB.temp

  if hasFluidRad and nf > 0:
    rebuildFluidRadiativeCouplingFromSnapshot(c, f)
  elif c.radWsgg.nAbsBands > 0 and nNodes > 0:
    let nB = c.radWsgg.nAbsBands + 1
    let sAmbLen = nNodes * MaxWsggBands
    if c.solidRadAmbBandW.len < sAmbLen: c.solidRadAmbBandW.setLen(sAmbLen)
    for k in 0 ..< sAmbLen: c.solidRadAmbBandW[k] = T(0)
    let np = c.fluidRadPatches
    for pi in 0 ..< np:
      let pk = c.fluidRadPatchKind[pi]; let po = c.fluidRadPatchOwn[pi]; let ps = c.fluidRadPatchSub[pi]
      if po < 0: continue
      let slot = solidNodeSlotOf(c, pk, po, ps)
      if slot >= 0:
        for b in 0 ..< nB:
          if b * np + pi < c.solidRadPatchAmbBand.len:
            c.solidRadAmbBandW[slot * MaxWsggBands + b] += c.solidRadPatchAmbBand[b * np + pi]

  var hasLatent = false
  if f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].thermal.enabled and f.phases[p].thermal.latentHeat > T(0) and
         f.phases[p].thermal.tLiquidus > f.phases[p].thermal.tSolidus:
        hasLatent = true
        break
  else:
    hasLatent = f.cfg.thermal.latentHeat > T(0) and f.cfg.thermal.tLiquidus > f.cfg.thermal.tSolidus

  if (hasBoiling or hasCond or hasVaporOpt) and f.vaporFrac.len != nf:
    f.vaporFrac.setLen(nf)
  for i in 0 ..< nf:
    f.scratch.thermH0[i] = f.enthalpy[i]
    f.scratch.thermHCur[i] = f.enthalpy[i]
    f.scratch.thermTStar[i] = f.temp[i]
    let tp = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
    if hasBoilingPhase(tp):
      let st3 = evalEnthalpyState3Phase(tp, f.enthalpy[i])
      f.scratch.thermCeFF[i] = st3.dH_dT
      f.scratch.thermTStar[i] = st3.temp
    else:
      f.scratch.thermCeFF[i] = evalEnthalpyState(tp, f.enthalpy[i]).dH_dT

  let h2 = f.kernel.h2
  let eps2 = T(0.01) * h2
  let invRho0Ref = T(1) / f.cfg.restDensity
  let nSb = f.staticBoundaryPos.len
  let hasSbTemp = nSb > 0 and f.staticBoundaryTemp.len == nSb
  let hasSbCondPer = nSb > 0 and f.staticBoundaryConductivityPerParticle.len == nSb
  let hasSbRobin = nSb > 0 and f.staticBoundaryRobinH.len == nSb
  let hasSbFlux = nSb > 0 and f.staticBoundaryImposedFlux.len == nSb
  let hasSbNorm = nSb > 0 and f.staticBoundaryNormal.len == nSb
  let hasStaticTherm =
    nSb > 0 and (
      (hasSbTemp and (f.staticBoundaryConductivity > T(0) or hasSbCondPer or hasSbRobin)) or
      hasSbFlux
    )
  let invXiWallFlux = T(1) / (if f.xiWallFlux > T(0): f.xiWallFlux else: T(XiWallFluxDirectedWendlandC2))
  let invXiWallFluxIso = T(1) / (if f.xiWallFluxIso > T(0): f.xiWallFluxIso else: T(XiWallFluxIsotropicWendlandC2))
  template coupledSbAreaEff(b: int; vi, vb: T; diff: Vec3[T]; r2, negWpor: T): T =
    block:
      var res = T(0)
      if hasSbNorm:
        let nb = f.staticBoundaryNormal[b]
        if lengthSq(nb) > T(1e-12):
          let dotN = dot(diff, nb)
          res = if dotN > T(0): invXiWallFlux * vi * vb * negWpor * dotN else: T(0)
        else:
          res = invXiWallFluxIso * vi * vb * negWpor * sqrt(r2)
      else:
        res = invXiWallFluxIso * vi * vb * negWpor * sqrt(r2)
      res
  let hasSurfBc = f.hasActiveThermalSurfaceBc()
  if hasSurfBc and f.scratch.surfDelta.len < nf:
    f.ensureSurfaceScratch(nf)
  let hasRad = f.hasActiveRadiation() or hasVaporOpt
  let hasSolidNonlinear = hasSolidRad or hasSoftEnthalpy
  let needsPicard = hasLatent or hasRad or hasSolidNonlinear or hasBoiling or hasCond
  let maxPicard =
    if hasBoiling: max(max(24, c.cfg.solidThermalPicardIters), f.cfg.thermalPicardIters)
    elif hasSolidNonlinear: max(max(16, c.cfg.solidThermalPicardIters), f.cfg.thermalPicardIters)
    elif hasRad or hasCond: max(16, f.cfg.thermalPicardIters)
    elif hasLatent: max(1, f.cfg.thermalPicardIters)
    else: 1
  let sigmaSB = T(StefanBoltzmannSigma)
  let tRadAmb = if c.cfg.radAmbientTemp > T(0): c.cfg.radAmbientTemp else: T(300)
  let maxIters = max(1, f.cfg.thermalMaxIters)
  let rTol = if f.cfg.thermalTol > T(0): f.cfg.thermalTol else: (when T is float32: T(1e-6) else: T(1e-12))

  let hetDb = c.hasDynHetThermal and c.dbHet.len >= dbCount and dbCount > 0
  let dbXiDir = T(1) / (if f.xiWallFlux > T(0): f.xiWallFlux else: T(XiWallFluxDirectedWendlandC2))
  let dbXiIso = T(1) / (if f.xiWallFluxIso > T(0): f.xiWallFluxIso else: T(XiWallFluxIsotropicWendlandC2))

  template dbPairConductance(bIdx: int32; ki, sK, vi, vb: T; diff: Vec3[T]; r2, negWpor: T; outDtG, outQpow: var T) =
    ## Slice 24: heterogeneous dynamic boundary sample conductance (Robin-Cleary series) + imposed flux power.
    ## Falls back to the Slice 23 Cleary conductance bit-identically when the sample is not heterogeneous.
    outDtG = T(0); outQpow = T(0)
    if hetDb and c.dbHet[bIdx]:
      let kb = c.dbCond[bIdx]
      let hb = c.dbRobinH[bIdx]
      let qb = c.dbFlux[bIdx]
      var aEff = T(0)
      if hb > T(0) or qb != T(0):
        let nb = c.dbNormal[bIdx]
        if lengthSq(nb) > T(1e-12):
          let dotN = dot(diff, nb)
          aEff = if dotN > T(0): dbXiDir * vi * vb * negWpor * dotN else: T(0)
        else:
          aEff = dbXiIso * vi * vb * negWpor * sqrt(r2)
      if ki > T(0) and (kb > T(0) or hb > T(0)):
        let gBase = vi * vb * negWpor * r2 / (r2 + eps2)
        outDtG = subDt * evalRobinWallConductance(ki, kb, hb, aEff, gBase)
      if qb != T(0) and aEff > T(0):
        outQpow = evalWallImposedFluxPower(qb, aEff)
    else:
      outDtG = subDt * vi * vb * clearyConductance(ki, sK) * negWpor * r2 / (r2 + eps2)

  template solidThermalLookup(bIdx: int32; outEnabled: var bool; outK, outT: var T; outNode: var int32) =
    let kind = c.dbKind[bIdx]
    let own = int(c.dbOwnerIdx[bIdx])
    let sub = int(c.dbSubIdx[bIdx])
    outEnabled = false; outK = T(0); outT = T(0); outNode = -1'i32
    if kind == MpKindRigid:
      if own < c.rigidThermal.len and c.rigidThermal[own].enabled and
         (c.rigidThermal[own].conductivity > T(0) or (hetDb and c.dbHet[bIdx])):
        outEnabled = true
        outK = c.rigidThermal[own].conductivity
        outNode = c.thermRigidNodeIdx[own]
        outT = if outNode >= 0: c.thermSolidTStar[outNode] else: c.rigidThermal[own].temp
    elif kind == MpKindSoft:
      if own < c.softThermal.len and c.softThermal[own].enabled and
         (c.softThermal[own].conductivity > T(0) or (hetDb and c.dbHet[bIdx])):
        outEnabled = true
        outK = c.softThermal[own].conductivity
        outNode = c.thermSoftNodeIdx[own]
        outT = if outNode >= 0: c.thermSolidTStar[outNode] else: c.softThermal[own].temp
    else:
      if own < c.artLinkThermal.len and sub < c.artLinkThermal[own].len and
         c.artLinkThermal[own][sub].enabled and
         (c.artLinkThermal[own][sub].conductivity > T(0) or (hetDb and c.dbHet[bIdx])):
        outEnabled = true
        outK = c.artLinkThermal[own][sub].conductivity
        outNode = c.thermArtNodeIdx[own][sub]
        outT = if outNode >= 0: c.thermSolidTStar[outNode] else: c.artLinkThermal[own][sub].temp

  template coupledThermDot(fVecA, fVecB, sVecA, sVecB: openArray[T]): T =
    var tot = mpDetDot1(fVecA, fVecB, nf, f.scratch.pcgChunkSums, pool)
    for k in 0 ..< nNodes: tot += sVecA[k] * sVecB[k]
    tot

  # Slice 24/25: resolve thermal nodes, effusivities & conductance of pair-aggregated solid-solid contact edges
  if useContactEdges:
    for ei in 0 ..< c.solidThermalEdges.len:
      var e = c.solidThermalEdges[ei]
      let pA = solidThermalProps(c, e.kindA, e.ownA, e.subA)
      let pB = solidThermalProps(c, e.kindB, e.ownB, e.subB)
      e.nodeA = if pA.enabled and pA.cap > T(0): solidThermalNodeOf(c, e.kindA, e.ownA, e.subA) else: -1'i32
      e.nodeB = if pB.enabled and pB.cap > T(0): solidThermalNodeOf(c, e.kindB, e.ownB, e.subB) else: -1'i32
      e.kA = pA.k; e.kB = pB.k
      e.eA = pA.eff; e.eB = pB.eff
      e.tA = pA.temp; e.tB = pB.temp
      e.conductance =
        if c.cfg.enableSolidContactConduction and pA.enabled and pB.enabled:
          evalSolidContactConductance(c.cfg.solidContactThermal, pA.k, pB.k, e.forceN)
        else: T(0)
      c.solidThermalEdges[ei] = e

  template solidHeatSource(k: int): T =
    block:
      let kindQ = c.thermSolidKind[k]
      let ownQ = int(c.thermSolidOwn[k])
      let subQ = int(c.thermSolidSub[k])
      if kindQ == MpKindRigid: c.rigidThermal[ownQ].heatSourceW
      elif kindQ == MpKindSoft: c.softThermal[ownQ].heatSourceW
      else: c.artLinkThermal[ownQ][subQ].heatSourceW

  template solidRadAmbient(k: int): T =
    block:
      let kindR = c.thermSolidKind[k]
      let ownR = int(c.thermSolidOwn[k])
      let subR = int(c.thermSolidSub[k])
      if kindR == MpKindRigid: c.rigidThermal[ownR].radAmbientExchange
      elif kindR == MpKindSoft: c.softThermal[ownR].radAmbientExchange
      else: c.artLinkThermal[ownR][subR].radAmbientExchange

  let hasWsgg = c.radWsgg.nAbsBands > 0
  if hasWsgg: c.lastPicardNonMonoHits = 0
  var totalIters = 0
  for pic in 0 ..< maxPicard:
    for k in 0 ..< nNodes:
      let cK = c.thermSolidC[k]
      let tK = c.thermSolidTStar[k]
      var dBase = cK
      var bK = -cK * (tK - c.thermSolidT0[k])
      if hasSoftEnthalpy and c.thermSolidHelmholtz[k]:
        let ownS = int(c.thermSolidOwn[k])
        let stS = c.softThermal[ownS]
        let tKf = float64(tK)
        let phiK = float64(evalStiffnessScale(stS.softeningModel, tK))
        let dPhiK = float64(evalStiffnessDeriv(stS.softeningModel, tK))
        let d2PhiK = float64(evalStiffnessDeriv2(stS.softeningModel, tK))
        let evK = evalSnhThermoO1(
          c.softStrainCurr[ownS], c.softMu0[ownS], c.softLam0[ownS],
          tKf, phiK, dPhiK, d2PhiK, stS.expansionModel, stS.useMayerComp,
        )
        let dU = (evK.uEl - c.thermSolidPrevUel[k]) +
                 (evK.uComp - c.thermSolidPrevUcomp[k]) -
                 c.thermSolidMechWork[k]
        bK = T(-float64(cK) * (tKf - float64(c.thermSolidT0[k])) - dU)
        let cEff = float64(cK) - tKf * evK.d2EdT2 + evK.dUCompdT
        dBase = T(max(cEff, 0.25 * float64(cK)))
      elif hasSoftEnthalpy and c.thermSolidSoftW0[k] > T(0):
        let ownS = int(c.thermSolidOwn[k])
        let sm = c.softThermal[ownS].softeningModel
        let w0 = c.thermSolidSoftW0[k]
        let phiK = evalStiffnessScale(sm, tK)
        let dPhiK = evalStiffnessDeriv(sm, tK)
        dBase = max(cK + dPhiK * w0, T(0.5) * cK)
        bK -= (phiK - c.thermSolidPhi0[k]) * w0
      let qsK = solidHeatSource(k)
      if qsK != T(0): bK += subDt * qsK
      if hasSolidRad:
        if hasWsgg:
          var wBands: array[MaxWsggBands, float64]
          var anyAmb = false
          if (k + 1) * MaxWsggBands <= c.solidRadAmbBandW.len:
            for b in 0 .. c.radWsgg.nAbsBands:
              let v = float64(c.solidRadAmbBandW[k * MaxWsggBands + b])
              wBands[b] = v
              if v > 0.0: anyAmb = true
          if anyAmb:
            let (gEff, flx) = evalMultiBandDirichletFluxAndDiagTan(
              c.radWsgg, wBands, float64(tK), float64(tRadAmb))
            bK -= T(float64(subDt) * flx)
            dBase += T(float64(subDt) * gEff)
        else:
          let wAmbK = solidRadAmbient(k)
          if wAmbK > T(0):
            bK -= subDt * sigmaSB * wAmbK * diffT4Factored(tK, tRadAmb)
            dBase += subDt * T(4) * sigmaSB * wAmbK * tK * tK * tK
      c.thermSolidBaseDiag[k] = dBase
      c.thermSolidDiag[k] = dBase
      c.thermSolidB[k] = bK

    if hasSolidRad:
      for ei in 0 ..< c.solidRadiativeEdges.len:
        let e = c.solidRadiativeEdges[ei]
        if e.wRad <= T(0):
          c.thermRadEdgeDtG[ei] = T(0)
          continue
        let nA = int(e.nodeA); let nB = int(e.nodeB)
        let tA = if nA >= 0: c.thermSolidTStar[nA] else: e.tA
        let tB = if nB >= 0: c.thermSolidTStar[nB] else: e.tB
        if hasWsgg:
          var wBands: array[MaxWsggBands, float64]
          for b in 0 .. c.radWsgg.nAbsBands: wBands[b] = float64(e.wBand[b])
          if nA >= 0 and nB >= 0:
            let (gEff, flx) = evalWsggEdgeLinearization(
              c.radWsgg, wBands, float64(tA), float64(tB), c.lastPicardNonMonoHits)
            let dtGr = T(float64(subDt) * gEff)
            let flux = T(float64(subDt) * flx)
            c.thermRadEdgeDtG[ei] = dtGr
            c.thermSolidDiag[nA] += dtGr; c.thermSolidDiag[nB] += dtGr
            c.thermSolidB[nA] -= flux; c.thermSolidB[nB] += flux
          elif nA >= 0:
            let (gEff, flx) = evalMultiBandDirichletFluxAndDiagTan(
              c.radWsgg, wBands, float64(tA), float64(tB))
            let dtGr = T(float64(subDt) * gEff)
            let flux = T(float64(subDt) * flx)
            c.thermRadEdgeDtG[ei] = dtGr
            c.thermSolidDiag[nA] += dtGr
            c.thermSolidB[nA] -= flux
          elif nB >= 0:
            let (gEff, flx) = evalMultiBandDirichletFluxAndDiagTan(
              c.radWsgg, wBands, float64(tB), float64(tA))
            let dtGr = T(float64(subDt) * gEff)
            let flux = T(float64(subDt) * flx)
            c.thermRadEdgeDtG[ei] = dtGr
            c.thermSolidDiag[nB] += dtGr
            c.thermSolidB[nB] -= flux
          else:
            c.thermRadEdgeDtG[ei] = T(0)
        else:
          let flux = subDt * sigmaSB * e.wRad * diffT4Factored(tA, tB)
          if nA >= 0 and nB >= 0:
            let tMax = max(tA, tB)
            let dtGr = subDt * T(4) * sigmaSB * e.wRad * tMax * tMax * tMax
            c.thermRadEdgeDtG[ei] = dtGr
            c.thermSolidDiag[nA] += dtGr; c.thermSolidDiag[nB] += dtGr
            c.thermSolidB[nA] -= flux; c.thermSolidB[nB] += flux
          elif nA >= 0:
            let dtGr = subDt * T(4) * sigmaSB * e.wRad * tA * tA * tA
            c.thermRadEdgeDtG[ei] = dtGr
            c.thermSolidDiag[nA] += dtGr
            c.thermSolidB[nA] -= flux
          elif nB >= 0:
            let dtGr = subDt * T(4) * sigmaSB * e.wRad * tB * tB * tB
            c.thermRadEdgeDtG[ei] = dtGr
            c.thermSolidDiag[nB] += dtGr
            c.thermSolidB[nB] += flux
          else:
            c.thermRadEdgeDtG[ei] = T(0)

    if useContactEdges:
      for ei in 0 ..< c.solidThermalEdges.len:
        let e = c.solidThermalEdges[ei]
        let nA = int(e.nodeA); let nB = int(e.nodeB)
        if e.conductance > T(0):
          let dtG = subDt * e.conductance
          if nA >= 0 and nB >= 0:
            let flux = dtG * (c.thermSolidTStar[nA] - c.thermSolidTStar[nB])
            c.thermSolidDiag[nA] += dtG; c.thermSolidDiag[nB] += dtG
            c.thermSolidB[nA] -= flux; c.thermSolidB[nB] += flux
          elif nA >= 0:
            c.thermSolidDiag[nA] += dtG
            c.thermSolidB[nA] -= dtG * (c.thermSolidTStar[nA] - e.tB)
          elif nB >= 0:
            c.thermSolidDiag[nB] += dtG
            c.thermSolidB[nB] -= dtG * (c.thermSolidTStar[nB] - e.tA)
        if hasFricHeat and e.frictionEnergyJ > T(0):
          let eta = clamp(c.cfg.frictionHeating.efficiency, T(0), T(1))
          let qTot = eta * e.frictionEnergyJ
          if qTot > T(0):
            let beta = evalFrictionHeatPartition(
              c.cfg.frictionHeating, e.kA, e.kB, e.eA, e.eB, e.sweepSpeedA, e.sweepSpeedB
            )
            if nA >= 0:
              c.thermSolidB[nA] += beta * qTot
            if nB >= 0:
              c.thermSolidB[nB] += (T(1) - beta) * qTot

    for i in 0 ..< nf:
      let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
      let rho0i = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
      let vi = mi / max(f.scratch.rho[i], T(0.25) * rho0i)
      let tpI = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
      let fvI = if hasBoiling or hasCond: coupledVaporFracOf(f, i) else: T(0)
      let ki = if tpI.enabled: (if hasBoiling: evalPhaseConductivity3Phase(tpI, fvI) else: tpI.conductivity) else: T(0)
      let vpI = if f.isMultiphase: f.phases[int(f.phaseId[i])].vaporPlume else: f.cfg.vaporPlume
      let boilI = if f.isMultiphase: f.phases[int(f.phaseId[i])].boiling else: f.cfg.boiling
      let xi = f.pos[i]; let ti = f.scratch.thermTStar[i]
      var dAcc = mi * f.scratch.thermCeFF[i]
      var bAcc = -mi * (f.scratch.thermHCur[i] - f.scratch.thermH0[i])
      if hasCombHeat:
        bAcc += f.combHeatJ[i]

      if ki > T(0) or (hasCond and vpI.enableCondensation) or (hasBoiling and boilI.enabled):
        template accFl(jIdx: int32) =
          let j = int(jIdx)
          if j != i:
            let tpJ = if f.isMultiphase: f.phases[int(f.phaseId[j])].thermal else: f.cfg.thermal
            let fvJ = if hasBoiling or hasCond: coupledVaporFracOf(f, j) else: T(0)
            let kj = if tpJ.enabled: (if hasBoiling: evalPhaseConductivity3Phase(tpJ, fvJ) else: tpJ.conductivity) else: T(0)
            if (ki > T(0) and kj > T(0)) or (hasCond and vpI.enableCondensation):
              let diff = xi - f.pos[j]
              let r2 = lengthSq(diff)
              if r2 < h2 and r2 > T(1e-24):
                let mj = if f.isMultiphase: f.pMass[j] else: f.particleMass
                let rho0j = if f.isMultiphase: f.phases[int(f.phaseId[j])].restDensity else: f.cfg.restDensity
                let vj = mj / max(f.scratch.rho[j], T(0.25) * rho0j)
                var gij = T(0)
                if ki > T(0) and kj > T(0):
                  gij += vi * vj * clearyConductance(ki, kj) * (-mpWPrimeOverR(f.kernel, r2)) * r2 / (r2 + eps2)
                if hasCond and vpI.enableCondensation:
                  let uRel = if i < f.vel.len and j < f.vel.len: length(f.vel[i] - f.vel[j]) else: T(0)
                  if ncgActive and i < f.gasFrac.len and j < f.gasFrac.len:
                    let ncgI = if f.isMultiphase: f.phases[int(f.phaseId[i])].ncg else: f.cfg.ncg
                    gij += evalPairCondConductance(vpI, ncgI, fvI, fvJ, f.gasFrac[i], f.gasFrac[j],
                      f.scratch.thermTStar[i], f.scratch.thermTStar[j], vi, vj, uRel)
                  else:
                    gij += evalRanzMarshallCondConductance(vpI, fvI, fvJ, vi, vj, uRel)
                let dtG = subDt * gij
                dAcc += dtG
                bAcc -= dtG * (ti - f.scratch.thermTStar[j])
        if useSlab:
          let cnt = int(f.scratch.ffSlab.counts[i])
          let base = i * int(f.scratch.ffSlab.maxSlab)
          let lim = min(cnt, int(f.scratch.ffSlab.maxSlab))
          for k in 0 ..< lim: accFl(f.scratch.ffSlab.slab[base + k])
          if f.scratch.ffSlab.hasOverflow and cnt > int(f.scratch.ffSlab.maxSlab):
            for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]):
              accFl(f.scratch.ffSlab.ovIdx[e])
        else:
          for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]): accFl(f.scratch.ffIdx[e])

        template accDb(bIdx: int32) =
          var sEn: bool; var sK, sT: T; var sNode: int32
          solidThermalLookup(bIdx, sEn, sK, sT, sNode)
          if sEn:
            let diff = xi - c.dbPos[bIdx]
            let r2 = lengthSq(diff)
            if r2 < h2 and r2 > T(1e-24):
              let vb = c.dbPsi[bIdx] * invRho0Ref
              let negWpor = -mpWPrimeOverR(f.kernel, r2)
              if hasBoiling and boilI.enabled and sT > boilI.tSat:
                var aEff = T(0)
                if hetDb and c.dbHet[bIdx] and lengthSq(c.dbNormal[bIdx]) > T(1e-12):
                  let dotN = dot(diff, c.dbNormal[bIdx])
                  aEff = if dotN > T(0): dbXiDir * vi * vb * negWpor * dotN else: T(0)
                else:
                  aEff = dbXiIso * vi * vb * negWpor * sqrt(r2)
                if aEff > T(0):
                  let (qBoil, hMaj, _) = evalNukiyamaFluxAndMajorant(boilI, sT)
                  let dtGmaj = subDt * aEff * hMaj
                  let dtQboil = subDt * aEff * qBoil
                  dAcc += dtGmaj
                  bAcc += dtQboil
                  if sNode >= 0:
                    c.thermSolidDiag[sNode] += dtGmaj
                    c.thermSolidB[sNode] -= dtQboil
              elif ki > T(0):
                var dtG, qPow: T
                dbPairConductance(bIdx, ki, sK, vi, vb, diff, r2, negWpor, dtG, qPow)
                let flux = dtG * (ti - sT)
                dAcc += dtG
                bAcc -= flux
                bAcc += subDt * qPow
                if sNode >= 0:
                  c.thermSolidDiag[sNode] += dtG
                  c.thermSolidB[sNode] += flux
        if useSlab:
          let dCnt = int(c.dbSlab.counts[i])
          let dBase = i * int(c.dbSlab.maxSlab)
          let dLim = min(dCnt, int(c.dbSlab.maxSlab))
          for dk in 0 ..< dLim: accDb(c.dbSlab.slab[dBase + dk])
          if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
            for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): accDb(c.dbSlab.ovIdx[e])
        else:
          for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): accDb(f.scratch.dbIdx[e])

      if hasStaticTherm and tpI.enabled:
        template accSb(bIdx: int32) =
          let b = int(bIdx)
          let xb = if useSlab: vec3(f.scratch.sbPosX[b], f.scratch.sbPosY[b], f.scratch.sbPosZ[b]) else: f.staticBoundaryPos[b]
          let diff = xi - xb
          let r2 = lengthSq(diff)
          if r2 < h2 and r2 > T(1e-24):
            let vb = f.staticBoundaryPsi[b] * invRho0Ref
            let negWpor = -mpWPrimeOverR(f.kernel, r2)
            let kb = if hasSbCondPer: f.staticBoundaryConductivityPerParticle[b] else: f.staticBoundaryConductivity
            let hb = if hasSbRobin: f.staticBoundaryRobinH[b] else: T(0)
            let qb = if hasSbFlux: f.staticBoundaryImposedFlux[b] else: T(0)
            let hasFoulB = hasWallSootThermal and f.sbFoulVol[b] > T(0)
            let aEff = if hb > T(0) or qb != T(0) or hasFoulB: coupledSbAreaEff(b, vi, vb, diff, r2, negWpor) else: T(0)
            if hasSbTemp and ki > T(0) and (kb > T(0) or hb > T(0)):
              let gBase = vi * vb * negWpor * r2 / (r2 + eps2)
              let gClean = evalRobinWallConductance(ki, kb, hb, aEff, gBase)
              var gEff = gClean
              if hasFoulB and aEff > T(0):
                let sfCfg = if f.isMultiphase and f.phases.len > 0: f.phases[int(f.phaseId[i])].wallSootThermal else: f.cfg.wallSootThermal
                if sfCfg.enabled:
                  let aPatch = T(pow(max(float64(vb), 1e-18), 2.0 / 3.0))
                  let deltaCake = evalCakeThicknessFromSolidVol(f.sbFoulVol[b], aPatch, sfCfg.porosity)
                  let kSoot = evalSootDepositConductivity(sfCfg, T(0.5) * (ti + f.staticBoundaryTemp[b]))
                  gEff = evalFouledRobinWallConductance(gClean, aEff, deltaCake / kSoot)
              let dtG = subDt * gEff
              dAcc += dtG
              bAcc -= dtG * (ti - f.staticBoundaryTemp[b])
            if qb != T(0) and aEff > T(0):
              bAcc += subDt * evalWallImposedFluxPower(qb, aEff)
        if useSlab:
          let sCnt = int(f.scratch.sbSlab.counts[i])
          let sBase = i * int(f.scratch.sbSlab.maxSlab)
          let sLim = min(sCnt, int(f.scratch.sbSlab.maxSlab))
          for sk in 0 ..< sLim: accSb(f.scratch.sbSlab.slab[sBase + sk])
          if f.scratch.sbSlab.hasOverflow and sCnt > int(f.scratch.sbSlab.maxSlab):
            for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]): accSb(f.scratch.sbSlab.ovIdx[e])
        else:
          for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]): accSb(f.scratch.sbIdx[e])

      if hasSurfBc:
        let sbc = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermalSurfaceBc else: f.cfg.thermalSurfaceBc
        if sbc.enabled:
          let di = f.scratch.surfDelta[i]
          if di > T(0):
            let dtVd = subDt * (mi / rho0i) * di
            let (qSurf, dqNeg) = evalSurfaceHeatFluxJac(sbc, ti)
            dAcc += dtVd * dqNeg
            bAcc += dtVd * qSurf


      if hasFluidRad and i < c.fluidRadOmega.len:
        let nNd = c.thermSolidKind.len
        let zi = int(c.fluidRadZoneOf[i])
        let mz = max(1, c.fluidRadZones)
        if hasWsgg:
          let nB = c.radWsgg.nAbsBands + 1
          for k in 0 ..< nNd:
            var wBands: array[MaxWsggBands, float64]
            var anyW = false
            let base = (i * nNd + k) * MaxWsggBands
            for b in 0 ..< nB:
              let v = float64(c.fluidRadWallBandW[base + b])
              wBands[b] = v
              if v > 0.0: anyW = true
            if anyW:
              let (gEff, flx) = evalWsggEdgeLinearization(
                c.radWsgg, wBands, float64(ti), float64(c.thermSolidTStar[k]), c.lastPicardNonMonoHits)
              let dtGr = T(float64(subDt) * gEff)
              let flux = T(float64(subDt) * flx)
              dAcc += dtGr; bAcc -= flux
              c.thermSolidDiag[k] += dtGr; c.thermSolidB[k] += flux
          block:
            var wBands: array[MaxWsggBands, float64]
            var anyA = false
            let base = i * MaxWsggBands
            for b in 0 ..< nB:
              let v = float64(c.fluidRadAmbBandW[base + b])
              wBands[b] = v
              if v > 0.0: anyA = true
            if anyA:
              let (gEff, flx) = evalMultiBandDirichletFluxAndDiagTan(
                c.radWsgg, wBands, float64(ti), float64(tRadAmb))
              dAcc += T(float64(subDt) * gEff)
              bAcc -= T(float64(subDt) * flx)
          for j in 0 ..< nf:
            if j == i: continue
            let zj = int(c.fluidRadZoneOf[j])
            if zi == zj: continue
            let omIJ = float64(c.fluidRadOmega[i]) * float64(c.fluidRadOmega[j])
            var wBands: array[MaxWsggBands, float64]
            var anyGG = false
            for b in 0 ..< nB:
              let v = float64(c.fluidRadGGBand[b * mz * mz + zi * mz + zj]) * omIJ
              wBands[b] = v
              if v > 0.0: anyGG = true
            if anyGG:
              let (gEff, flx) = evalWsggEdgeLinearization(
                c.radWsgg, wBands, float64(ti), float64(f.scratch.thermTStar[j]), c.lastPicardNonMonoHits)
              dAcc += T(float64(subDt) * gEff)
              bAcc -= T(float64(subDt) * flx)
        else:
          for k in 0 ..< nNd:
            let w = c.fluidRadWallW[i * nNd + k]
            if w > T(0):
              let ts = c.thermSolidTStar[k]
              let flux = subDt * sigmaSB * w * diffT4Factored(ti, ts)
              let tMax = max(ti, ts)
              let dtGr = subDt * T(4) * sigmaSB * w * tMax * tMax * tMax
              dAcc += dtGr
              bAcc -= flux
              c.thermSolidDiag[k] += dtGr
              c.thermSolidB[k] += flux
          if c.fluidRadDirW[i] > T(0):
            let ti2 = ti * ti
            let flux = subDt * sigmaSB * (c.fluidRadDirW[i] * ti2 * ti2 - c.fluidRadDirT4[i])
            dAcc += subDt * T(4) * sigmaSB * c.fluidRadDirW[i] * ti * ti2
            bAcc -= flux
          if c.fluidRadAmbW[i] > T(0):
            let w = c.fluidRadAmbW[i]
            bAcc -= subDt * sigmaSB * w * diffT4Factored(ti, tRadAmb)
            let tMax = max(ti, tRadAmb)
            dAcc += subDt * T(4) * sigmaSB * w * tMax * tMax * tMax
          for j in 0 ..< nf:
            if j == i: continue
            let zj = int(c.fluidRadZoneOf[j])
            if zi == zj: continue
            let wgg = c.fluidRadGG[zi * mz + zj]
            if wgg <= T(0): continue
            let w = wgg * c.fluidRadOmega[i] * c.fluidRadOmega[j]
            let tj = f.scratch.thermTStar[j]
            let tMax = max(ti, tj)
            dAcc += subDt * T(4) * sigmaSB * w * tMax * tMax * tMax
            bAcc -= subDt * sigmaSB * w * diffT4Factored(ti, tj)
      if hasP1Coupled:
        if hasWsgg:
          let (pWcI, kContI, sigTrI) = p1WsggParamsOf(c, f, i)
          for j in 0 ..< nf:
            if j == i: continue
            let diff = xi - f.pos[j]
            let r2 = lengthSq(diff)
            if r2 < h2 and r2 > T(1e-24):
              let mj = if f.isMultiphase: f.pMass[j] else: f.particleMass
              let rho0j = if f.isMultiphase: f.phases[int(f.phaseId[j])].restDensity else: f.cfg.restDensity
              let vj = mj / max(f.scratch.rho[j], T(0.25) * rho0j)
              let (pWcJ, kContJ, sigTrJ) = p1WsggParamsOf(c, f, j)
              let wGeom = float64(vi * vj * (-mpWPrimeOverR(f.kernel, r2)) * r2 / (r2 + eps2))
              let (gEff, flx) = evalWsggFluxLimitedP1Edge(
                c.radWsgg, pWcI, pWcJ, sigTrI, sigTrJ,
                float64(ti), float64(f.scratch.thermTStar[j]),
                float64(vi), float64(vj), wGeom,
                coupledFluxLimOf(f, i, j), c.lastPicardNonMonoHits,
                kContI, kContJ)
              dAcc += T(float64(subDt) * gEff)
              bAcc -= T(float64(subDt) * flx)
        else:
          let betaI = p1BetaOf(f, i)
          for j in 0 ..< nf:
            if j == i: continue
            let diff = xi - f.pos[j]
            let r2 = lengthSq(diff)
            if r2 < h2 and r2 > T(1e-24):
              let betaSum = betaI + p1BetaOf(f, j)
              if betaSum <= T(0): continue
              let mj = if f.isMultiphase: f.pMass[j] else: f.particleMass
              let rho0j = if f.isMultiphase: f.phases[int(f.phaseId[j])].restDensity else: f.cfg.restDensity
              let vj = mj / max(f.scratch.rho[j], T(0.25) * rho0j)
              let wDiffRaw = vi * vj * (T(8.0/3.0) / betaSum) * (-mpWPrimeOverR(f.kernel, r2)) * r2 / (r2 + eps2)
              let wDiff = evalFluxLimitedP1Weight(wDiffRaw, vi, vj, coupledFluxLimOf(f, i, j))
              let tj = f.scratch.thermTStar[j]
              let tMax = max(ti, tj)
              dAcc += subDt * T(4) * sigmaSB * wDiff * tMax * tMax * tMax
              bAcc -= subDt * sigmaSB * wDiff * diffT4Factored(ti, tj)

      f.scratch.thermDiag[i] = max(dAcc, T(1e-30))
      f.scratch.thermB[i] = bAcc

    if hasSolidNonlinear:
      var maxRelRes = T(0)
      for k in 0 ..< nNodes:
        let scale = max(c.thermSolidDiag[k] * max(max(abs(c.thermSolidTStar[k]), abs(c.thermSolidT0[k])), T(1)), T(1e-30))
        let rel = abs(c.thermSolidB[k]) / scale
        if rel > maxRelRes: maxRelRes = rel
      for i in 0 ..< nf:
        let scale = max(f.scratch.thermDiag[i] * max(max(abs(f.scratch.thermTStar[i]), abs(f.temp[i])), T(1)), T(1e-30))
        let rel = abs(f.scratch.thermB[i]) / scale
        if rel > maxRelRes: maxRelRes = rel
      if maxRelRes <= (when T is float32: T(1e-6) else: T(1e-14)):
        break
    let bNorm = sqrt(coupledThermDot(f.scratch.thermB, f.scratch.thermB, c.thermSolidB, c.thermSolidB))
    if bNorm <= T(1e-30): break
    let tolAbs = rTol * max(bNorm, T(1e-12))

    for i in 0 ..< nf:
      f.scratch.thermDt[i] = T(0)
      let ri = f.scratch.thermB[i]
      f.scratch.thermR[i] = ri
      let zi = ri / f.scratch.thermDiag[i]
      f.scratch.thermZ[i] = zi; f.scratch.thermP[i] = zi
    for k in 0 ..< nNodes:
      c.thermSolidDt[k] = T(0)
      let rk = c.thermSolidB[k]
      c.thermSolidR[k] = rk
      let zk = rk / max(c.thermSolidDiag[k], T(1e-30))
      c.thermSolidZ[k] = zk; c.thermSolidP[k] = zk

    var rz = coupledThermDot(f.scratch.thermR, f.scratch.thermZ, c.thermSolidR, c.thermSolidZ)
    var it = 0
    while it < maxIters:
      let rNorm = sqrt(coupledThermDot(f.scratch.thermR, f.scratch.thermR, c.thermSolidR, c.thermSolidR))
      if rNorm <= tolAbs: break
      for k in 0 ..< nNodes: c.thermSolidAp[k] = c.thermSolidBaseDiag[k] * c.thermSolidP[k]
      if hasSolidRad:
        for ei in 0 ..< c.solidRadiativeEdges.len:
          let dtGr = c.thermRadEdgeDtG[ei]
          if dtGr <= T(0): continue
          let e = c.solidRadiativeEdges[ei]
          let nA = int(e.nodeA); let nB = int(e.nodeB)
          if nA >= 0 and nB >= 0:
            let fVal = dtGr * (c.thermSolidP[nA] - c.thermSolidP[nB])
            c.thermSolidAp[nA] += fVal; c.thermSolidAp[nB] -= fVal
          elif nA >= 0:
            c.thermSolidAp[nA] += dtGr * c.thermSolidP[nA]
          elif nB >= 0:
            c.thermSolidAp[nB] += dtGr * c.thermSolidP[nB]
      if useContactEdges:
        for ei in 0 ..< c.solidThermalEdges.len:
          let e = c.solidThermalEdges[ei]
          if e.conductance <= T(0): continue
          let dtG = subDt * e.conductance
          let nA = int(e.nodeA); let nB = int(e.nodeB)
          if nA >= 0 and nB >= 0:
            let fVal = dtG * (c.thermSolidP[nA] - c.thermSolidP[nB])
            c.thermSolidAp[nA] += fVal; c.thermSolidAp[nB] -= fVal
          elif nA >= 0:
            c.thermSolidAp[nA] += dtG * c.thermSolidP[nA]
          elif nB >= 0:
            c.thermSolidAp[nB] += dtG * c.thermSolidP[nB]
      for i in 0 ..< nf:
        let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
        let rho0i = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
        let vi = mi / max(f.scratch.rho[i], T(0.25) * rho0i)
        let tpI = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
        let fvI = if hasBoiling or hasCond: coupledVaporFracOf(f, i) else: T(0)
        let ki = if tpI.enabled: (if hasBoiling: evalPhaseConductivity3Phase(tpI, fvI) else: tpI.conductivity) else: T(0)
        let vpI = if f.isMultiphase: f.phases[int(f.phaseId[i])].vaporPlume else: f.cfg.vaporPlume
        let boilI = if f.isMultiphase: f.phases[int(f.phaseId[i])].boiling else: f.cfg.boiling
        let xi = f.pos[i]; let ui = f.scratch.thermP[i]
        var ax = mi * f.scratch.thermCeFF[i] * ui
        if ki > T(0) or (hasCond and vpI.enableCondensation) or (hasBoiling and boilI.enabled):
          template mvFl(jIdx: int32) =
            let j = int(jIdx)
            if j != i:
              let tpJ = if f.isMultiphase: f.phases[int(f.phaseId[j])].thermal else: f.cfg.thermal
              let fvJ = if hasBoiling or hasCond: coupledVaporFracOf(f, j) else: T(0)
              let kj = if tpJ.enabled: (if hasBoiling: evalPhaseConductivity3Phase(tpJ, fvJ) else: tpJ.conductivity) else: T(0)
              if (ki > T(0) and kj > T(0)) or (hasCond and vpI.enableCondensation):
                let diff = xi - f.pos[j]
                let r2 = lengthSq(diff)
                if r2 < h2 and r2 > T(1e-24):
                  let mj = if f.isMultiphase: f.pMass[j] else: f.particleMass
                  let rho0j = if f.isMultiphase: f.phases[int(f.phaseId[j])].restDensity else: f.cfg.restDensity
                  let vj = mj / max(f.scratch.rho[j], T(0.25) * rho0j)
                  var gij = T(0)
                  if ki > T(0) and kj > T(0):
                    gij += vi * vj * clearyConductance(ki, kj) * (-mpWPrimeOverR(f.kernel, r2)) * r2 / (r2 + eps2)
                  if hasCond and vpI.enableCondensation:
                    let uRel = if i < f.vel.len and j < f.vel.len: length(f.vel[i] - f.vel[j]) else: T(0)
                    if ncgActive and i < f.gasFrac.len and j < f.gasFrac.len:
                      let ncgI = if f.isMultiphase: f.phases[int(f.phaseId[i])].ncg else: f.cfg.ncg
                      gij += evalPairCondConductance(vpI, ncgI, fvI, fvJ, f.gasFrac[i], f.gasFrac[j],
                        f.scratch.thermTStar[i], f.scratch.thermTStar[j], vi, vj, uRel)
                    else:
                      gij += evalRanzMarshallCondConductance(vpI, fvI, fvJ, vi, vj, uRel)
                  ax += subDt * gij * (ui - f.scratch.thermP[j])
          if useSlab:
            let cnt = int(f.scratch.ffSlab.counts[i])
            let base = i * int(f.scratch.ffSlab.maxSlab)
            let lim = min(cnt, int(f.scratch.ffSlab.maxSlab))
            for k in 0 ..< lim: mvFl(f.scratch.ffSlab.slab[base + k])
            if f.scratch.ffSlab.hasOverflow and cnt > int(f.scratch.ffSlab.maxSlab):
              for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]):
                mvFl(f.scratch.ffSlab.ovIdx[e])
          else:
            for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]): mvFl(f.scratch.ffIdx[e])

          template mvDb(bIdx: int32) =
            var sEn: bool; var sK, sT: T; var sNode: int32
            solidThermalLookup(bIdx, sEn, sK, sT, sNode)
            if sEn:
              let diff = xi - c.dbPos[bIdx]
              let r2 = lengthSq(diff)
              if r2 < h2 and r2 > T(1e-24):
                let vb = c.dbPsi[bIdx] * invRho0Ref
                let negWpor = -mpWPrimeOverR(f.kernel, r2)
                if hasBoiling and boilI.enabled and sT > boilI.tSat:
                  var aEff = T(0)
                  if hetDb and c.dbHet[bIdx] and lengthSq(c.dbNormal[bIdx]) > T(1e-12):
                    let dotN = dot(diff, c.dbNormal[bIdx])
                    aEff = if dotN > T(0): dbXiDir * vi * vb * negWpor * dotN else: T(0)
                  else:
                    aEff = dbXiIso * vi * vb * negWpor * sqrt(r2)
                  if aEff > T(0):
                    let (_, hMaj, _) = evalNukiyamaFluxAndMajorant(boilI, sT)
                    let dtGmaj = subDt * aEff * hMaj
                    if sNode >= 0:
                      let fVal = dtGmaj * (ui - c.thermSolidP[sNode])
                      ax += fVal
                      c.thermSolidAp[sNode] -= fVal
                    else:
                      ax += dtGmaj * ui
                elif ki > T(0):
                  var dtG, qPow: T
                  dbPairConductance(bIdx, ki, sK, vi, vb, diff, r2, negWpor, dtG, qPow)
                  if sNode >= 0:
                    let fVal = dtG * (ui - c.thermSolidP[sNode])
                    ax += fVal
                    c.thermSolidAp[sNode] -= fVal
                  else:
                    ax += dtG * ui
          if useSlab:
            let dCnt = int(c.dbSlab.counts[i])
            let dBase = i * int(c.dbSlab.maxSlab)
            let dLim = min(dCnt, int(c.dbSlab.maxSlab))
            for dk in 0 ..< dLim: mvDb(c.dbSlab.slab[dBase + dk])
            if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
              for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): mvDb(c.dbSlab.ovIdx[e])
          else:
            for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): mvDb(f.scratch.dbIdx[e])

          if hasStaticTherm and hasSbTemp:
            template mvSb(bIdx: int32) =
              let b = int(bIdx)
              let kb = if hasSbCondPer: f.staticBoundaryConductivityPerParticle[b] else: f.staticBoundaryConductivity
              let hb = if hasSbRobin: f.staticBoundaryRobinH[b] else: T(0)
              if kb > T(0) or hb > T(0):
                let xb = if useSlab: vec3(f.scratch.sbPosX[b], f.scratch.sbPosY[b], f.scratch.sbPosZ[b]) else: f.staticBoundaryPos[b]
                let diff = xi - xb
                let r2 = lengthSq(diff)
                if r2 < h2 and r2 > T(1e-24):
                  let vb = f.staticBoundaryPsi[b] * invRho0Ref
                  let negWpor = -mpWPrimeOverR(f.kernel, r2)
                  let hasFoulB = hasWallSootThermal and f.sbFoulVol[b] > T(0)
                  let aEff = if hb > T(0) or hasFoulB: coupledSbAreaEff(b, vi, vb, diff, r2, negWpor) else: T(0)
                  let gBase = vi * vb * negWpor * r2 / (r2 + eps2)
                  let gClean = evalRobinWallConductance(ki, kb, hb, aEff, gBase)
                  var gEff = gClean
                  if hasFoulB and aEff > T(0):
                    let sfCfg = if f.isMultiphase and f.phases.len > 0: f.phases[int(f.phaseId[i])].wallSootThermal else: f.cfg.wallSootThermal
                    if sfCfg.enabled:
                      let aPatch = T(pow(max(float64(vb), 1e-18), 2.0 / 3.0))
                      let deltaCake = evalCakeThicknessFromSolidVol(f.sbFoulVol[b], aPatch, sfCfg.porosity)
                      let kSoot = evalSootDepositConductivity(sfCfg, T(0.5) * (f.scratch.thermTStar[i] + f.staticBoundaryTemp[b]))
                      gEff = evalFouledRobinWallConductance(gClean, aEff, deltaCake / kSoot)
                  ax += subDt * gEff * ui
            if useSlab:
              let sCnt = int(f.scratch.sbSlab.counts[i])
              let sBase = i * int(f.scratch.sbSlab.maxSlab)
              let sLim = min(sCnt, int(f.scratch.sbSlab.maxSlab))
              for sk in 0 ..< sLim: mvSb(f.scratch.sbSlab.slab[sBase + sk])
              if f.scratch.sbSlab.hasOverflow and sCnt > int(f.scratch.sbSlab.maxSlab):
                for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]): mvSb(f.scratch.sbSlab.ovIdx[e])
            else:
              for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]): mvSb(f.scratch.sbIdx[e])
        if hasSurfBc:
          let sbc = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermalSurfaceBc else: f.cfg.thermalSurfaceBc
          if sbc.enabled:
            let di = f.scratch.surfDelta[i]
            if di > T(0):
              let dtVd = subDt * (mi / rho0i) * di
              let (_, dqNeg) = evalSurfaceHeatFluxJac(sbc, f.scratch.thermTStar[i])
              ax += dtVd * dqNeg * ui

        if hasFluidRad and i < c.fluidRadOmega.len:
          let ti = f.scratch.thermTStar[i]
          let nNd = c.thermSolidKind.len
          let zi = int(c.fluidRadZoneOf[i])
          let mz = max(1, c.fluidRadZones)
          if hasWsgg:
            let nB = c.radWsgg.nAbsBands + 1
            var dummyHits = 0
            for k in 0 ..< nNd:
              var wBands: array[MaxWsggBands, float64]
              var anyW = false
              let base = (i * nNd + k) * MaxWsggBands
              for b in 0 ..< nB:
                let v = float64(c.fluidRadWallBandW[base + b])
                wBands[b] = v
                if v > 0.0: anyW = true
              if anyW:
                let (gEff, _) = evalWsggEdgeLinearization(
                  c.radWsgg, wBands, float64(ti), float64(c.thermSolidTStar[k]), dummyHits)
                let fVal = T(float64(subDt) * gEff) * (ui - c.thermSolidP[k])
                ax += fVal
                c.thermSolidAp[k] -= fVal
            block:
              var wBands: array[MaxWsggBands, float64]
              var anyA = false
              let base = i * MaxWsggBands
              for b in 0 ..< nB:
                let v = float64(c.fluidRadAmbBandW[base + b])
                wBands[b] = v
                if v > 0.0: anyA = true
              if anyA:
                let (gEff, _) = evalMultiBandDirichletFluxAndDiagTan(
                  c.radWsgg, wBands, float64(ti), float64(tRadAmb))
                ax += T(float64(subDt) * gEff) * ui
            for j in 0 ..< nf:
              if j == i: continue
              let zj = int(c.fluidRadZoneOf[j])
              if zi == zj: continue
              let omIJ = float64(c.fluidRadOmega[i]) * float64(c.fluidRadOmega[j])
              var wBands: array[MaxWsggBands, float64]
              var anyGG = false
              for b in 0 ..< nB:
                let v = float64(c.fluidRadGGBand[b * mz * mz + zi * mz + zj]) * omIJ
                wBands[b] = v
                if v > 0.0: anyGG = true
              if anyGG:
                let (gEff, _) = evalWsggEdgeLinearization(
                  c.radWsgg, wBands, float64(ti), float64(f.scratch.thermTStar[j]), dummyHits)
                ax += T(float64(subDt) * gEff) * (ui - f.scratch.thermP[j])
          else:
            for k in 0 ..< nNd:
              let w = c.fluidRadWallW[i * nNd + k]
              if w > T(0):
                let ts = c.thermSolidTStar[k]
                let tMax = max(ti, ts)
                let dtGr = subDt * T(4) * sigmaSB * w * tMax * tMax * tMax
                let fVal = dtGr * (ui - c.thermSolidP[k])
                ax += fVal
                c.thermSolidAp[k] -= fVal
            if c.fluidRadDirW[i] > T(0):
              ax += subDt * T(4) * sigmaSB * c.fluidRadDirW[i] * ti * ti * ti * ui
            if c.fluidRadAmbW[i] > T(0):
              let tMax = max(ti, tRadAmb)
              ax += subDt * T(4) * sigmaSB * c.fluidRadAmbW[i] * tMax * tMax * tMax * ui
            for j in 0 ..< nf:
              if j == i: continue
              let zj = int(c.fluidRadZoneOf[j])
              if zi == zj: continue
              let wgg = c.fluidRadGG[zi * mz + zj]
              if wgg <= T(0): continue
              let w = wgg * c.fluidRadOmega[i] * c.fluidRadOmega[j]
              let tj = f.scratch.thermTStar[j]
              let tMax = max(ti, tj)
              ax += subDt * T(4) * sigmaSB * w * tMax * tMax * tMax * (ui - f.scratch.thermP[j])
        if hasP1Coupled:
          let ti = f.scratch.thermTStar[i]
          if hasWsgg:
            var dummyHits = 0
            let (pWcI, kContI, sigTrI) = p1WsggParamsOf(c, f, i)
            for j in 0 ..< nf:
              if j == i: continue
              let diff = xi - f.pos[j]
              let r2 = lengthSq(diff)
              if r2 < h2 and r2 > T(1e-24):
                let mj = if f.isMultiphase: f.pMass[j] else: f.particleMass
                let rho0j = if f.isMultiphase: f.phases[int(f.phaseId[j])].restDensity else: f.cfg.restDensity
                let vj = mj / max(f.scratch.rho[j], T(0.25) * rho0j)
                let (pWcJ, kContJ, sigTrJ) = p1WsggParamsOf(c, f, j)
                let wGeom = float64(vi * vj * (-mpWPrimeOverR(f.kernel, r2)) * r2 / (r2 + eps2))
                let (gEff, _) = evalWsggFluxLimitedP1Edge(
                  c.radWsgg, pWcI, pWcJ, sigTrI, sigTrJ,
                  float64(ti), float64(f.scratch.thermTStar[j]),
                  float64(vi), float64(vj), wGeom,
                  coupledFluxLimOf(f, i, j), dummyHits,
                  kContI, kContJ)
                ax += T(float64(subDt) * gEff) * (ui - f.scratch.thermP[j])
          else:
            let betaI = p1BetaOf(f, i)
            for j in 0 ..< nf:
              if j == i: continue
              let diff = xi - f.pos[j]
              let r2 = lengthSq(diff)
              if r2 < h2 and r2 > T(1e-24):
                let betaSum = betaI + p1BetaOf(f, j)
                if betaSum <= T(0): continue
                let mj = if f.isMultiphase: f.pMass[j] else: f.particleMass
                let rho0j = if f.isMultiphase: f.phases[int(f.phaseId[j])].restDensity else: f.cfg.restDensity
                let vj = mj / max(f.scratch.rho[j], T(0.25) * rho0j)
                let wDiffRaw = vi * vj * (T(8.0/3.0) / betaSum) * (-mpWPrimeOverR(f.kernel, r2)) * r2 / (r2 + eps2)
                let wDiff = evalFluxLimitedP1Weight(wDiffRaw, vi, vj, coupledFluxLimOf(f, i, j))
                let tj = f.scratch.thermTStar[j]
                let tMax = max(ti, tj)
                ax += subDt * T(4) * sigmaSB * wDiff * tMax * tMax * tMax * (ui - f.scratch.thermP[j])

        f.scratch.thermAp[i] = ax

      let pap = coupledThermDot(f.scratch.thermP, f.scratch.thermAp, c.thermSolidP, c.thermSolidAp)
      if pap <= T(1e-30): break
      let alpha = rz / pap
      for i in 0 ..< nf:
        f.scratch.thermDt[i] += alpha * f.scratch.thermP[i]
        let ri = f.scratch.thermR[i] - alpha * f.scratch.thermAp[i]
        f.scratch.thermR[i] = ri
        f.scratch.thermZ[i] = ri / f.scratch.thermDiag[i]
      for k in 0 ..< nNodes:
        c.thermSolidDt[k] += alpha * c.thermSolidP[k]
        let rk = c.thermSolidR[k] - alpha * c.thermSolidAp[k]
        c.thermSolidR[k] = rk
        c.thermSolidZ[k] = rk / max(c.thermSolidDiag[k], T(1e-30))
      let rzNew = coupledThermDot(f.scratch.thermR, f.scratch.thermZ, c.thermSolidR, c.thermSolidZ)
      if abs(rz) <= T(1e-30):
        inc it; break
      let beta = rzNew / rz
      for i in 0 ..< nf: f.scratch.thermP[i] = f.scratch.thermZ[i] + beta * f.scratch.thermP[i]
      for k in 0 ..< nNodes: c.thermSolidP[k] = c.thermSolidZ[k] + beta * c.thermSolidP[k]
      rz = rzNew
      inc it
    totalIters += it

    var damp = T(1)
    if hasSolidNonlinear:
      for k in 0 ..< nNodes:
        let dtk = c.thermSolidDt[k]
        if dtk < T(0):
          let maxDrop = T(0.5) * max(c.thermSolidTStar[k], T(1e-6))
          if -dtk > maxDrop:
            damp = min(damp, maxDrop / (-dtk))

    var maxRelDt = T(0)
    if hasBoiling:
      for i in 0 ..< nf:
        let dti = if damp < T(1): damp * f.scratch.thermDt[i] else: f.scratch.thermDt[i]
        let tp = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
        if hasBoilingPhase(tp):
          f.scratch.thermHCur[i] = advanceEnthalpy3PhasePiecewise(tp, f.scratch.thermHCur[i], f.scratch.thermCeFF[i], dti)
          let st3 = evalEnthalpyState3Phase(tp, f.scratch.thermHCur[i])
          f.scratch.thermTStar[i] = st3.temp
          f.scratch.thermCeFF[i] = st3.dH_dT
          let rel = abs(dti) / max(abs(st3.temp), T(1))
          if rel > maxRelDt: maxRelDt = rel
        else:
          let tNew = f.scratch.thermTStar[i] + dti
          f.scratch.thermTStar[i] = tNew
          let hStar = enthalpyFromTemp(tp, tNew)
          f.scratch.thermHCur[i] = hStar
          f.scratch.thermCeFF[i] = evalEnthalpyState(tp, hStar).dH_dT
          let rel = abs(dti) / max(abs(tNew), T(1))
          if rel > maxRelDt: maxRelDt = rel
      for k in 0 ..< nNodes:
        let dtk = if damp < T(1): damp * c.thermSolidDt[k] else: c.thermSolidDt[k]
        let tNew = c.thermSolidTStar[k] + dtk
        c.thermSolidTStar[k] = tNew
        let rel = abs(dtk) / max(abs(tNew), T(1))
        if rel > maxRelDt: maxRelDt = rel
      if not hasSolidNonlinear and maxRelDt <= (when T is float32: T(1e-5) else: T(1e-10)):
        break
    else:
      for i in 0 ..< nf:
        let dti = if damp < T(1): damp * f.scratch.thermDt[i] else: f.scratch.thermDt[i]
        let tNew = f.scratch.thermTStar[i] + dti
        f.scratch.thermTStar[i] = tNew
        let rel = abs(dti) / max(abs(tNew), T(1))
        if rel > maxRelDt: maxRelDt = rel
      for k in 0 ..< nNodes:
        let dtk = if damp < T(1): damp * c.thermSolidDt[k] else: c.thermSolidDt[k]
        let tNew = c.thermSolidTStar[k] + dtk
        c.thermSolidTStar[k] = tNew
        let rel = abs(dtk) / max(abs(tNew), T(1))
        if rel > maxRelDt: maxRelDt = rel

      if needsPicard:
        for i in 0 ..< nf:
          let tp = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
          let hStar = enthalpyFromTemp(tp, f.scratch.thermTStar[i])
          f.scratch.thermHCur[i] = hStar
          f.scratch.thermCeFF[i] = evalEnthalpyState(tp, hStar).dH_dT
        if not hasSolidNonlinear and maxRelDt <= (when T is float32: T(1e-5) else: T(1e-10)):
          break

  # Conservative pairwise & surface flux enthalpy/energy update at converged T*
  for k in 0 ..< nNodes: c.thermSolidB[k] = T(0) # reuse thermSolidB as qIn accumulator
  for i in 0 ..< nf:
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let rho0i = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
    let vi = mi / max(f.scratch.rho[i], T(0.25) * rho0i)
    let tpI = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
    let fvI = if hasBoiling or hasCond: coupledVaporFracOf(f, i) else: T(0)
    let ki = if tpI.enabled: (if hasBoiling: evalPhaseConductivity3Phase(tpI, fvI) else: tpI.conductivity) else: T(0)
    let vpI = if f.isMultiphase: f.phases[int(f.phaseId[i])].vaporPlume else: f.cfg.vaporPlume
    let boilI = if f.isMultiphase: f.phases[int(f.phaseId[i])].boiling else: f.cfg.boiling
    let xi = f.pos[i]; let ti = f.scratch.thermTStar[i]
    var qOut = T(0)
    if ki > T(0) or (hasCond and vpI.enableCondensation) or (hasBoiling and boilI.enabled):
      template cfFl(jIdx: int32) =
        let j = int(jIdx)
        if j != i:
          let tpJ = if f.isMultiphase: f.phases[int(f.phaseId[j])].thermal else: f.cfg.thermal
          let fvJ = if hasBoiling or hasCond: coupledVaporFracOf(f, j) else: T(0)
          let kj = if tpJ.enabled: (if hasBoiling: evalPhaseConductivity3Phase(tpJ, fvJ) else: tpJ.conductivity) else: T(0)
          if (ki > T(0) and kj > T(0)) or (hasCond and vpI.enableCondensation):
            let diff = xi - f.pos[j]
            let r2 = lengthSq(diff)
            if r2 < h2 and r2 > T(1e-24):
              let mj = if f.isMultiphase: f.pMass[j] else: f.particleMass
              let rho0j = if f.isMultiphase: f.phases[int(f.phaseId[j])].restDensity else: f.cfg.restDensity
              let vj = mj / max(f.scratch.rho[j], T(0.25) * rho0j)
              var gij = T(0)
              if ki > T(0) and kj > T(0):
                gij += vi * vj * clearyConductance(ki, kj) * (-mpWPrimeOverR(f.kernel, r2)) * r2 / (r2 + eps2)
              if hasCond and vpI.enableCondensation:
                let uRel = if i < f.vel.len and j < f.vel.len: length(f.vel[i] - f.vel[j]) else: T(0)
                if ncgActive and i < f.gasFrac.len and j < f.gasFrac.len:
                  let ncgI = if f.isMultiphase: f.phases[int(f.phaseId[i])].ncg else: f.cfg.ncg
                  gij += evalPairCondConductance(vpI, ncgI, fvI, fvJ, f.gasFrac[i], f.gasFrac[j],
                    f.scratch.thermTStar[i], f.scratch.thermTStar[j], vi, vj, uRel)
                else:
                  gij += evalRanzMarshallCondConductance(vpI, fvI, fvJ, vi, vj, uRel)
              qOut += subDt * gij * (ti - f.scratch.thermTStar[j])
      if useSlab:
        let cnt = int(f.scratch.ffSlab.counts[i])
        let base = i * int(f.scratch.ffSlab.maxSlab)
        let lim = min(cnt, int(f.scratch.ffSlab.maxSlab))
        for k in 0 ..< lim: cfFl(f.scratch.ffSlab.slab[base + k])
        if f.scratch.ffSlab.hasOverflow and cnt > int(f.scratch.ffSlab.maxSlab):
          for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]):
            cfFl(f.scratch.ffSlab.ovIdx[e])
      else:
        for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]): cfFl(f.scratch.ffIdx[e])

      template cfDb(bIdx: int32) =
        var sEn: bool; var sK, sT: T; var sNode: int32
        solidThermalLookup(bIdx, sEn, sK, sT, sNode)
        if sEn:
          let diff = xi - c.dbPos[bIdx]
          let r2 = lengthSq(diff)
          if r2 < h2 and r2 > T(1e-24):
            let vb = c.dbPsi[bIdx] * invRho0Ref
            let negWpor = -mpWPrimeOverR(f.kernel, r2)
            if hasBoiling and boilI.enabled and sT > boilI.tSat:
              var aEff = T(0)
              if hetDb and c.dbHet[bIdx] and lengthSq(c.dbNormal[bIdx]) > T(1e-12):
                let dotN = dot(diff, c.dbNormal[bIdx])
                aEff = if dotN > T(0): dbXiDir * vi * vb * negWpor * dotN else: T(0)
              else:
                aEff = dbXiIso * vi * vb * negWpor * sqrt(r2)
              if aEff > T(0):
                let (qBoil, _, _) = evalNukiyamaFluxAndMajorant(boilI, sT)
                let dtQboil = subDt * aEff * qBoil
                qOut -= dtQboil
                if sNode >= 0: c.thermSolidB[sNode] -= dtQboil
            elif ki > T(0):
              var dtG, qPow: T
              dbPairConductance(bIdx, ki, sK, vi, vb, diff, r2, negWpor, dtG, qPow)
              let flux = dtG * (ti - sT)
              qOut += flux
              qOut -= subDt * qPow
              if sNode >= 0: c.thermSolidB[sNode] += flux
      if useSlab:
        let dCnt = int(c.dbSlab.counts[i])
        let dBase = i * int(c.dbSlab.maxSlab)
        let dLim = min(dCnt, int(c.dbSlab.maxSlab))
        for dk in 0 ..< dLim: cfDb(c.dbSlab.slab[dBase + dk])
        if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
          for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): cfDb(c.dbSlab.ovIdx[e])
      else:
        for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): cfDb(f.scratch.dbIdx[e])
    if hasStaticTherm and tpI.enabled:
      template cfSb(bIdx: int32) =
        let b = int(bIdx)
        let xb = if useSlab: vec3(f.scratch.sbPosX[b], f.scratch.sbPosY[b], f.scratch.sbPosZ[b]) else: f.staticBoundaryPos[b]
        let diff = xi - xb
        let r2 = lengthSq(diff)
        if r2 < h2 and r2 > T(1e-24):
          let vb = f.staticBoundaryPsi[b] * invRho0Ref
          let negWpor = -mpWPrimeOverR(f.kernel, r2)
          let kb = if hasSbCondPer: f.staticBoundaryConductivityPerParticle[b] else: f.staticBoundaryConductivity
          let hb = if hasSbRobin: f.staticBoundaryRobinH[b] else: T(0)
          let qb = if hasSbFlux: f.staticBoundaryImposedFlux[b] else: T(0)
          let hasFoulB = hasWallSootThermal and f.sbFoulVol[b] > T(0)
          let aEff = if hb > T(0) or qb != T(0) or hasFoulB: coupledSbAreaEff(b, vi, vb, diff, r2, negWpor) else: T(0)
          if hasSbTemp and ki > T(0) and (kb > T(0) or hb > T(0)):
            let gBase = vi * vb * negWpor * r2 / (r2 + eps2)
            let gClean = evalRobinWallConductance(ki, kb, hb, aEff, gBase)
            var gEff = gClean
            if hasFoulB and aEff > T(0):
              let sfCfg = if f.isMultiphase and f.phases.len > 0: f.phases[int(f.phaseId[i])].wallSootThermal else: f.cfg.wallSootThermal
              if sfCfg.enabled:
                let aPatch = T(pow(max(float64(vb), 1e-18), 2.0 / 3.0))
                let deltaCake = evalCakeThicknessFromSolidVol(f.sbFoulVol[b], aPatch, sfCfg.porosity)
                let kSoot = evalSootDepositConductivity(sfCfg, T(0.5) * (ti + f.staticBoundaryTemp[b]))
                gEff = evalFouledRobinWallConductance(gClean, aEff, deltaCake / kSoot)
            qOut += subDt * gEff * (ti - f.staticBoundaryTemp[b])
          if qb != T(0) and aEff > T(0):
            qOut -= subDt * evalWallImposedFluxPower(qb, aEff)
      if useSlab:
        let sCnt = int(f.scratch.sbSlab.counts[i])
        let sBase = i * int(f.scratch.sbSlab.maxSlab)
        let sLim = min(sCnt, int(f.scratch.sbSlab.maxSlab))
        for sk in 0 ..< sLim: cfSb(f.scratch.sbSlab.slab[sBase + sk])
        if f.scratch.sbSlab.hasOverflow and sCnt > int(f.scratch.sbSlab.maxSlab):
          for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]): cfSb(f.scratch.sbSlab.ovIdx[e])
      else:
        for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]): cfSb(f.scratch.sbIdx[e])
    if hasSurfBc:
      let sbc = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermalSurfaceBc else: f.cfg.thermalSurfaceBc
      if sbc.enabled:
        let di = f.scratch.surfDelta[i]
        if di > T(0):
          let dtVd = subDt * (mi / rho0i) * di
          qOut -= dtVd * evalSurfaceHeatFlux(sbc, ti)

    if hasFluidRad and i < c.fluidRadOmega.len:
      let nNd = c.thermSolidKind.len
      let zi = int(c.fluidRadZoneOf[i])
      let mz = max(1, c.fluidRadZones)
      if hasWsgg:
        let nB = c.radWsgg.nAbsBands + 1
        var dummyHits = 0
        for k in 0 ..< nNd:
          var wBands: array[MaxWsggBands, float64]
          var anyW = false
          let base = (i * nNd + k) * MaxWsggBands
          for b in 0 ..< nB:
            let v = float64(c.fluidRadWallBandW[base + b])
            wBands[b] = v
            if v > 0.0: anyW = true
          if anyW:
            let (_, flx) = evalWsggEdgeLinearization(
              c.radWsgg, wBands, float64(ti), float64(c.thermSolidTStar[k]), dummyHits)
            let flux = T(float64(subDt) * flx)
            qOut += flux
            c.thermSolidB[k] += flux
        block:
          var wBands: array[MaxWsggBands, float64]
          var anyA = false
          let base = i * MaxWsggBands
          for b in 0 ..< nB:
            let v = float64(c.fluidRadAmbBandW[base + b])
            wBands[b] = v
            if v > 0.0: anyA = true
          if anyA:
            let (_, flx) = evalMultiBandDirichletFluxAndDiagTan(
              c.radWsgg, wBands, float64(ti), float64(tRadAmb))
            qOut += T(float64(subDt) * flx)
        for j in 0 ..< nf:
          if j == i: continue
          let zj = int(c.fluidRadZoneOf[j])
          if zi == zj: continue
          let omIJ = float64(c.fluidRadOmega[i]) * float64(c.fluidRadOmega[j])
          var wBands: array[MaxWsggBands, float64]
          var anyGG = false
          for b in 0 ..< nB:
            let v = float64(c.fluidRadGGBand[b * mz * mz + zi * mz + zj]) * omIJ
            wBands[b] = v
            if v > 0.0: anyGG = true
          if anyGG:
            let (_, flx) = evalWsggEdgeLinearization(
              c.radWsgg, wBands, float64(ti), float64(f.scratch.thermTStar[j]), dummyHits)
            qOut += T(float64(subDt) * flx)
      else:
        for k in 0 ..< nNd:
          let w = c.fluidRadWallW[i * nNd + k]
          if w > T(0):
            let flux = subDt * sigmaSB * w * diffT4Factored(ti, c.thermSolidTStar[k])
            qOut += flux
            c.thermSolidB[k] += flux
        if c.fluidRadDirW[i] > T(0):
          let ti2 = ti * ti
          qOut += subDt * sigmaSB * (c.fluidRadDirW[i] * ti2 * ti2 - c.fluidRadDirT4[i])
        if c.fluidRadAmbW[i] > T(0):
          qOut += subDt * sigmaSB * c.fluidRadAmbW[i] * diffT4Factored(ti, tRadAmb)
        for j in 0 ..< nf:
          if j == i: continue
          let zj = int(c.fluidRadZoneOf[j])
          if zi == zj: continue
          let wgg = c.fluidRadGG[zi * mz + zj]
          if wgg <= T(0): continue
          let w = wgg * c.fluidRadOmega[i] * c.fluidRadOmega[j]
          qOut += subDt * sigmaSB * w * diffT4Factored(ti, f.scratch.thermTStar[j])
    if hasP1Coupled:
      if hasWsgg:
        var dummyHits = 0
        let (pWcI, kContI, sigTrI) = p1WsggParamsOf(c, f, i)
        for j in 0 ..< nf:
          if j == i: continue
          let diff = xi - f.pos[j]
          let r2 = lengthSq(diff)
          if r2 < h2 and r2 > T(1e-24):
            let mj = if f.isMultiphase: f.pMass[j] else: f.particleMass
            let rho0j = if f.isMultiphase: f.phases[int(f.phaseId[j])].restDensity else: f.cfg.restDensity
            let vj = mj / max(f.scratch.rho[j], T(0.25) * rho0j)
            let (pWcJ, kContJ, sigTrJ) = p1WsggParamsOf(c, f, j)
            let wGeom = float64(vi * vj * (-mpWPrimeOverR(f.kernel, r2)) * r2 / (r2 + eps2))
            let (_, flx) = evalWsggFluxLimitedP1Edge(
              c.radWsgg, pWcI, pWcJ, sigTrI, sigTrJ,
              float64(ti), float64(f.scratch.thermTStar[j]),
              float64(vi), float64(vj), wGeom,
              coupledFluxLimOf(f, i, j), dummyHits,
              kContI, kContJ)
            qOut += T(float64(subDt) * flx)
      else:
        let betaI = p1BetaOf(f, i)
        for j in 0 ..< nf:
          if j == i: continue
          let diff = xi - f.pos[j]
          let r2 = lengthSq(diff)
          if r2 < h2 and r2 > T(1e-24):
            let betaSum = betaI + p1BetaOf(f, j)
            if betaSum <= T(0): continue
            let mj = if f.isMultiphase: f.pMass[j] else: f.particleMass
            let rho0j = if f.isMultiphase: f.phases[int(f.phaseId[j])].restDensity else: f.cfg.restDensity
            let vj = mj / max(f.scratch.rho[j], T(0.25) * rho0j)
            let wDiffRaw = vi * vj * (T(8.0/3.0) / betaSum) * (-mpWPrimeOverR(f.kernel, r2)) * r2 / (r2 + eps2)
            let wDiff = evalFluxLimitedP1Weight(wDiffRaw, vi, vj, coupledFluxLimOf(f, i, j))
            qOut += subDt * sigmaSB * wDiff * diffT4Factored(ti, f.scratch.thermTStar[j])

    if hasCombHeat:
      qOut -= f.combHeatJ[i]
    f.scratch.thermB[i] = f.scratch.thermH0[i] - qOut / max(mi, T(1e-30))

  if useContactEdges:
    for ei in 0 ..< c.solidThermalEdges.len:
      let e = c.solidThermalEdges[ei]
      let nA = int(e.nodeA); let nB = int(e.nodeB)
      if e.conductance > T(0):
        let dtG = subDt * e.conductance
        if nA >= 0 and nB >= 0:
          let flux = dtG * (c.thermSolidTStar[nA] - c.thermSolidTStar[nB])
          c.thermSolidB[nA] -= flux; c.thermSolidB[nB] += flux
        elif nA >= 0:
          c.thermSolidB[nA] -= dtG * (c.thermSolidTStar[nA] - e.tB)
        elif nB >= 0:
          c.thermSolidB[nB] -= dtG * (c.thermSolidTStar[nB] - e.tA)
      if hasFricHeat and e.frictionEnergyJ > T(0):
        let eta = clamp(c.cfg.frictionHeating.efficiency, T(0), T(1))
        let qTot = eta * e.frictionEnergyJ
        if qTot > T(0):
          let beta = evalFrictionHeatPartition(
            c.cfg.frictionHeating, e.kA, e.kB, e.eA, e.eB, e.sweepSpeedA, e.sweepSpeedB
          )
          if nA >= 0:
            c.thermSolidB[nA] += beta * qTot
          if nB >= 0:
            c.thermSolidB[nB] += (T(1) - beta) * qTot
  if not hasSolidNonlinear:
    for k in 0 ..< nNodes:
      let qsK = solidHeatSource(k)
      c.thermSolidTStar[k] = c.thermSolidT0[k] + (c.thermSolidB[k] + subDt * qsK) / max(c.thermSolidC[k], T(1e-30))

  # Commit converged fluid & solid thermal states
  for i in 0 ..< nf:
    let tp = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
    let hNew = f.scratch.thermB[i]
    if hasBoilingPhase(tp):
      let st3 = evalEnthalpyState3Phase(tp, hNew)
      f.enthalpy[i] = hNew
      f.temp[i] = st3.temp
      f.liquidFrac[i] = st3.liquidFrac
      if f.vaporFrac.len == nf: f.vaporFrac[i] = st3.vaporFrac
    else:
      let st = evalEnthalpyState(tp, hNew)
      f.enthalpy[i] = hNew
      f.temp[i] = st.temp
      f.liquidFrac[i] = st.liquidFrac
  for idx in 0 ..< nNodes:
    let kind = c.thermSolidKind[idx]
    let own = int(c.thermSolidOwn[idx])
    let sub = int(c.thermSolidSub[idx])
    if kind == MpKindRigid: c.rigidThermal[own].temp = c.thermSolidTStar[idx]
    elif kind == MpKindSoft:
      c.softThermal[own].temp = c.thermSolidTStar[idx]
      if c.thermSolidHelmholtz[idx] and own < c.softStrainPrev.len and own < c.softStrainCurr.len:
        c.softStrainPrev[own] = c.softStrainCurr[own]
        c.softStrainPrevValid[own] = true
    else: c.artLinkThermal[own][sub].temp = c.thermSolidTStar[idx]
  totalIters

proc applyCoupledMarangoniSolidReaction[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: var PbfFluidSystem[T];
  softs: var openArray[SoftBody[T]];
  arts: var openArray[Articulation[T]];
  subDt: T;
  dbCount: int;
  useSlab: bool;
) =
  ## Canonical ascending-i equal-and-opposite fluid-solid CSS Marangoni reaction impulses (-F_ib).
  ## Assumes computeSurfaceUnityGrad and applyMarangoniCss have populated f.scratch.marPi.
  let nf = f.pos.len
  if nf == 0 or dbCount == 0 or subDt <= T(0): return
  let h2 = f.kernel.h2
  let invRho0Ref = T(1) / f.cfg.restDensity
  for i in 0 ..< nf:
    let piI = f.scratch.marPi[i]
    if piI.xx == T(0) and piI.yy == T(0) and piI.zz == T(0) and
       piI.xy == T(0) and piI.xz == T(0) and piI.yz == T(0):
      continue
    let xi = f.pos[i]
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let rho0i = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
    let rhoi = if f.scratch.rho[i] > T(0): max(f.scratch.rho[i], T(0.25) * rho0i) else: rho0i
    let vi = mi / rhoi
    let facBase = vi * invRho0Ref * subDt
    var jFluid = zeroVec3[T]()

    template accDb(bIdx: int32) =
      let b = int(bIdx)
      let xb = c.dbPos[b]
      let diff = xi - xb
      let r2 = lengthSq(diff)
      if r2 < h2 and r2 > T(1e-24):
        let gw = evalGradW(f.kernel, diff, sqrt(r2))
        let pI = mulSymMat3Vec3(piI, gw.x, gw.y, gw.z)
        # Volume-weighted wall impulse V_i * V_b * Pi_i * gradW * dt (identical to single-phase, density-ratio invariant)
        let impFluid = vec3(pI.x, pI.y, pI.z) * (c.dbPsi[b] * facBase)
        jFluid = jFluid + impFluid
        let impSolid = -impFluid
        let kind = c.dbKind[b]
        let own = c.dbOwnerIdx[b]
        let sub = c.dbSubIdx[b]
        if kind == MpKindRigid:
          if c.rViews[own].isDyn:
            c.rLinImp[own] = c.rLinImp[own] + impSolid
            c.rAngImp[own] = c.rAngImp[own] + cross(xb - c.rViews[own].pos, impSolid)
            c.rTouched[own] = true
        elif kind == MpKindSoft:
          let tv = c.softBinds[own].triVerts[sub]
          let bw = c.softBinds[own].baryWeights[sub]
          for k in 0 ..< 3:
            let vIdx = tv[k]
            let wv = softs[own].invMass[vIdx]
            if wv > T(0) and bw[k] > T(0):
              softs[own].vel[vIdx] = softs[own].vel[vIdx] + impSolid * (bw[k] * wv)
        else:
          let xW = arts[own].xWorld[sub]
          c.artLinkImp[own][sub] = c.artLinkImp[own][sub] + worldPointWrenchInLink(xW, xb, impSolid)

    if useSlab:
      let dCnt = int(c.dbSlab.counts[i])
      let dBase = i * int(c.dbSlab.maxSlab)
      let dLim = min(dCnt, int(c.dbSlab.maxSlab))
      for dk in 0 ..< dLim: accDb(c.dbSlab.slab[dBase + dk])
      if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
        for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): accDb(c.dbSlab.ovIdx[e])
    else:
      for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): accDb(f.scratch.dbIdx[e])

    if jFluid.x != T(0) or jFluid.y != T(0) or jFluid.z != T(0):
      let invMi = if f.isMultiphase: f.pInvMass[i] else: f.invParticleMass
      f.vel[i] = f.vel[i] + jFluid * invMi
      if useSlab:
        f.scratch.velX[i] = f.vel[i].x
        f.scratch.velY[i] = f.vel[i].y
        f.scratch.velZ[i] = f.vel[i].z


proc applyCoupledTripleLineWallReaction*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: PbfFluidSystem[T];
  softs: var openArray[SoftBody[T]];
  arts: var openArray[Articulation[T]];
  subDt: T;
  dbCount: int;
  useSlab: bool;
) =
  ## Canonical ascending-i equal-and-opposite dynamic boundary reaction impulses for TL-CSS wetting:
  ## dp_{b <- i} = -(V_b W_ib / W_sum,i) * F_TL,i * dt, with torque lever arm at x_i
  ## so both linear and angular momentum conserve to machine precision.
  let nf = f.pos.len
  if nf == 0 or dbCount == 0 or subDt <= T(0): return
  if f.scratch.tlForceX.len < nf or f.scratch.wallWSum.len < nf: return
  let h2 = f.kernel.h2
  let invRho0Ref = T(1) / f.cfg.restDensity
  for i in 0 ..< nf:
    let wsum = f.scratch.wallWSum[i]
    if wsum <= T(0): continue
    let fTl = vec3(f.scratch.tlForceX[i], f.scratch.tlForceY[i], f.scratch.tlForceZ[i])
    if fTl.x == T(0) and fTl.y == T(0) and fTl.z == T(0): continue
    let xi = f.pos[i]
    let invWSum = T(1) / wsum
    let baseImp = fTl * (-subDt * invWSum)

    template accDb(bIdx: int32) =
      let b = int(bIdx)
      let diff = xi - c.dbPos[b]
      let r2 = lengthSq(diff)
      if r2 < h2 and r2 > T(1e-24):
        let vb = c.dbPsi[b] * invRho0Ref
        let impSolid = baseImp * (vb * evalW(f.kernel, sqrt(r2)))
        let kind = c.dbKind[b]
        let own = c.dbOwnerIdx[b]
        let sub = c.dbSubIdx[b]
        if kind == MpKindRigid:
          if c.rViews[own].isDyn:
            c.rLinImp[own] = c.rLinImp[own] + impSolid
            c.rAngImp[own] = c.rAngImp[own] + cross(xi - c.rViews[own].pos, impSolid)
            c.rTouched[own] = true
        elif kind == MpKindSoft:
          let tv = c.softBinds[own].triVerts[sub]
          let bw = c.softBinds[own].baryWeights[sub]
          for k in 0 ..< 3:
            let vIdx = tv[k]
            let wv = softs[own].invMass[vIdx]
            if wv > T(0) and bw[k] > T(0):
              softs[own].vel[vIdx] = softs[own].vel[vIdx] + impSolid * (bw[k] * wv)
        else:
          let xW = arts[own].xWorld[sub]
          c.artLinkImp[own][sub] = c.artLinkImp[own][sub] + worldPointWrenchInLink(xW, xi, impSolid)

    if useSlab:
      let dCnt = int(c.dbSlab.counts[i])
      let dBase = i * int(c.dbSlab.maxSlab)
      let dLim = min(dCnt, int(c.dbSlab.maxSlab))
      for dk in 0 ..< dLim: accDb(c.dbSlab.slab[dBase + dk])
      if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
        for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): accDb(c.dbSlab.ovIdx[e])
    else:
      for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): accDb(f.scratch.dbIdx[e])

proc applyPorousRigidDarcyDrag*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: var PbfFluidSystem[T];
  w: var PhysicsWorld[T];
  subDt: T;
  dbCount: int;
  useSlab: bool;
  useJacobi: bool = false;
  flushRigid: bool = false;
) =
  ## Two-way porous Darcy-Forchheimer drag between fluid particles and porous dynamic rigid bodies.
  ## Supports both Gauss-Seidel (useJacobi = false) and per-body count-scaled Jacobi (useJacobi = true).
  ## Conserves linear & angular momentum to machine precision and dissipates kinetic energy monotonically.
  let nf = f.pos.len
  let nr = c.rigidBinds.len
  if nf == 0 or nr == 0 or dbCount == 0 or subDt <= T(0) or not c.hasActivePorousRigid():
    return
  if c.porousCount.len != nr:
    c.porousCount.setLen(nr)
  if c.porousTouchStamp.len != nr:
    c.porousTouchStamp.setLen(nr)
  for r in 0 ..< nr:
    c.porousCount[r] = 0'i32
    c.porousTouchStamp[r] = -1'i32
    if c.rViews[r].isDyn:
      let dIdx = int(c.rDenseIdx[r])
      let sim = w.arena.sims[dIdx]
      c.rVel[r] = w.arena.states[dIdx].linVel + c.rLinImp[r] * sim.invMass
      c.rOmega[r] = w.arena.states[dIdx].angVel + sim.invInertiaWorld * c.rAngImp[r]

  let h2 = f.kernel.h2
  if useJacobi:
    # Pass 1: count unique coupled fluid particles N_B per porous dynamic rigid body B
    for i in 0 ..< nf:
      let stamp = int32(i)
      let xi = f.pos[i]
      template countDb(bIdx: int32) =
        let b = int(bIdx)
        if c.dbKind[b] == MpKindRigid:
          let own = int(c.dbOwnerIdx[b])
          if own < c.porousRigid.len and c.porousRigid[own].kind != dpkNone and c.rViews[own].isDyn:
            if c.porousTouchStamp[own] != stamp and lengthSq(xi - c.dbPos[b]) < h2:
              c.porousTouchStamp[own] = stamp
              inc c.porousCount[own]
      if useSlab:
        let dCnt = int(c.dbSlab.counts[i])
        let dBase = i * int(c.dbSlab.maxSlab)
        let dLim = min(dCnt, int(c.dbSlab.maxSlab))
        for dk in 0 ..< dLim: countDb(c.dbSlab.slab[dBase + dk])
        if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
          for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): countDb(c.dbSlab.ovIdx[e])
      else:
        for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): countDb(f.scratch.dbIdx[e])
    for r in 0 ..< nr:
      c.porousTouchStamp[r] = -1'i32

  # Pass 2: canonical ascending-i Citardauq impulse solve per unique (fluid i, porous dynamic body r)
  for i in 0 ..< nf:
    let stamp = int32(i)
    let xi = f.pos[i]
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let invMi = if f.isMultiphase: f.pInvMass[i] else: f.invParticleMass
    let rho0Rest = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
    let rDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].rheology else: f.cfg.rheology
    let muF = if rDef.viscosity > T(0): rDef.viscosity elif rDef.muMin > T(0): rDef.muMin else: T(1e-3)
    var touchedFluid = false

    template solveDb(bIdx: int32) =
      let b = int(bIdx)
      if c.dbKind[b] == MpKindRigid:
        let own = int(c.dbOwnerIdx[b])
        if own < c.porousRigid.len and c.porousRigid[own].kind != dpkNone and c.rViews[own].isDyn:
          if c.porousTouchStamp[own] != stamp and lengthSq(xi - c.dbPos[b]) < h2:
            c.porousTouchStamp[own] = stamp
            let dDef = c.porousRigid[own]
            if dDef.kind == dpkAnisotropicPorous:
              let k1 = if dDef.permPrincipal.x > T(0): dDef.permPrincipal.x else: dDef.permeability
              let k2 = if dDef.permPrincipal.y > T(0): dDef.permPrincipal.y else: dDef.permeability
              let k3 = if dDef.permPrincipal.z > T(0): dDef.permPrincipal.z else: dDef.permeability
              if rho0Rest > T(0) and k1 > T(0) and k2 > T(0) and k3 > T(0):
                let rArm = xi - c.rViews[own].pos
                let vB = c.rVel[own] + cross(c.rOmega[own], rArm)
                let u0 = f.vel[i] - vB
                if lengthSq(u0) > T(1e-40):
                  let dIdx = int(c.rDenseIdx[own])
                  let sim = w.arena.sims[dIdx]
                  let scaleN = if useJacobi: T(max(1'i32, c.porousCount[own])) else: T(1)
                  let c0 = vec3(T(0), rArm.z, -rArm.y)
                  let c1 = vec3(-rArm.z, T(0), rArm.x)
                  let c2 = vec3(rArm.y, -rArm.x, T(0))
                  let ic0 = sim.invInertiaWorld * c0
                  let ic1 = sim.invInertiaWorld * c1
                  let ic2 = sim.invInertiaWorld * c2
                  let wEff = SymMat3[T](
                    xx: invMi + scaleN * (sim.invMass + dot(c0, ic0)),
                    xy: scaleN * dot(c0, ic1),
                    xz: scaleN * dot(c0, ic2),
                    yy: invMi + scaleN * (sim.invMass + dot(c1, ic1)),
                    yz: scaleN * dot(c1, ic2),
                    zz: invMi + scaleN * (sim.invMass + dot(c2, ic2)),
                  )
                  let qK = dDef.permOrientation
                  let qK2 = qK.x * qK.x + qK.y * qK.y + qK.z * qK.z + qK.w * qK.w
                  let qWorld = if qK2 <= T(1e-24): sim.rot else: normalize(sim.rot * normalize(qK))
                  let sol = solveAnisoDarcyForchheimerPrincipal(
                    u0, wEff, subDt * mi, qWorld, k1, k2, k3, muF / rho0Rest, max(T(0), dDef.forchheimer)
                  )
                  let impFluid = sol.jImp
                  let impSolid = -impFluid
                  f.vel[i] = f.vel[i] + impFluid * invMi
                  c.rLinImp[own] = c.rLinImp[own] + impSolid
                  c.rAngImp[own] = c.rAngImp[own] + cross(rArm, impSolid)
                  c.rTouched[own] = true
                  touchedFluid = true
                  if not useJacobi:
                    c.rVel[own] = c.rVel[own] + impSolid * sim.invMass
                    c.rOmega[own] = c.rOmega[own] + sim.invInertiaWorld * cross(rArm, impSolid)
            else:
              var alphaD = T(0); var betaF = T(0)
              case dDef.kind
              of dpkNone, dpkAnisotropicPorous: discard
              of dpkConstantPorous:
                let (aD, bF) = evalConstantPorousCoeffs(dDef, muF, rho0Rest)
                alphaD = aD; betaF = bF
              of dpkMushyCarmanKozeny:
                let fl = if f.liquidFrac.len == nf: f.liquidFrac[i] else: T(0)
                alphaD = evalCarmanKozenyAlpha(dDef, fl, rho0Rest)
              if alphaD > T(0) or betaF > T(0):
                let rArm = xi - c.rViews[own].pos
                let vB = c.rVel[own] + cross(c.rOmega[own], rArm)
                let u0 = f.vel[i] - vB
                let s0 = length(u0)
                if s0 > T(1e-20):
                  let uh = u0 * (T(1) / s0)
                  let rxu = cross(rArm, uh)
                  let dIdx = int(c.rDenseIdx[own])
                  let sim = w.arena.sims[dIdx]
                  let wB = sim.invMass + dot(rxu, sim.invInertiaWorld * rxu)
                  let scaleN = if useJacobi: T(max(1'i32, c.porousCount[own])) else: T(1)
                  let wEff = invMi + scaleN * wB
                  let sWeight = mi * wEff
                  let u1 = solveImplicitDarcyForchheimer(u0, subDt, alphaD, betaF, sWeight)
                  let impFluid = (u1 - u0) * (T(1) / wEff)
                  let impSolid = -impFluid
                  f.vel[i] = f.vel[i] + impFluid * invMi
                  c.rLinImp[own] = c.rLinImp[own] + impSolid
                  c.rAngImp[own] = c.rAngImp[own] + cross(rArm, impSolid)
                  c.rTouched[own] = true
                  touchedFluid = true
                  if not useJacobi:
                    c.rVel[own] = c.rVel[own] + impSolid * sim.invMass
                    c.rOmega[own] = c.rOmega[own] + sim.invInertiaWorld * cross(rArm, impSolid)

    if useSlab:
      let dCnt = int(c.dbSlab.counts[i])
      let dBase = i * int(c.dbSlab.maxSlab)
      let dLim = min(dCnt, int(c.dbSlab.maxSlab))
      for dk in 0 ..< dLim: solveDb(c.dbSlab.slab[dBase + dk])
      if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
        for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): solveDb(c.dbSlab.ovIdx[e])
    else:
      for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): solveDb(f.scratch.dbIdx[e])

    if touchedFluid and useSlab:
      f.scratch.velX[i] = f.vel[i].x
      f.scratch.velY[i] = f.vel[i].y
      f.scratch.velZ[i] = f.vel[i].z

  if flushRigid:
    for r in 0 ..< nr:
      if c.rTouched[r]:
        let dIdx = int(c.rDenseIdx[r])
        let sim = w.arena.sims[dIdx]
        w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + c.rLinImp[r] * sim.invMass
        w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * c.rAngImp[r]
        w.wakeBody(c.rigidBinds[r].handle)
        c.rLinImp[r] = zeroVec3[T]()
        c.rAngImp[r] = zeroVec3[T]()
        c.rTouched[r] = false

proc applyPorousSoftDarcyDrag*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: var PbfFluidSystem[T];
  softs: var openArray[SoftBody[T]];
  subDt: T;
  dbCount: int;
  useSlab: bool;
  useJacobi: bool = false;
) =
  ## Two-way porous Darcy-Forchheimer drag between fluid particles and porous SoftBody[T] meshes.
  ## Uses nearest-sample (i, s) deduplication, respects pinned vertices (invMass == 0),
  ## and supports Gauss-Seidel (useJacobi = false) and per-vertex-N_v Jacobi (useJacobi = true).
  let nf = f.pos.len
  let ns = c.softBinds.len
  if nf == 0 or ns == 0 or dbCount == 0 or subDt <= T(0) or not c.hasActivePorousSoft():
    return
  if c.porousSoftBestB.len != ns:
    c.porousSoftBestB.setLen(ns)
    c.porousSoftBestR2.setLen(ns)
    c.porousSoftVertCount.setLen(ns)
    c.porousSoftVertImp.setLen(ns)
  for s in 0 ..< ns:
    let nv = softs[s].vel.len
    if c.porousSoftVertCount[s].len != nv: c.porousSoftVertCount[s].setLen(nv)
    if c.porousSoftVertImp[s].len != nv: c.porousSoftVertImp[s].setLen(nv)
    if useJacobi:
      for v in 0 ..< nv:
        c.porousSoftVertCount[s][v] = 0'i32
        c.porousSoftVertImp[s][v] = zeroVec3[T]()

  let h2 = f.kernel.h2
  if useJacobi:
    # Pass 1: count unique nearest-sample (i, s) couplings per vertex v
    for i in 0 ..< nf:
      for s in 0 ..< ns:
        c.porousSoftBestB[s] = -1'i32
        c.porousSoftBestR2[s] = h2
      let xi = f.pos[i]
      template findBest(bIdx: int32) =
        let b = int(bIdx)
        if c.dbKind[b] == MpKindSoft:
          let own = int(c.dbOwnerIdx[b])
          if own < c.porousSoft.len and c.porousSoft[own].kind != dpkNone:
            let r2 = lengthSq(xi - c.dbPos[b])
            if r2 < c.porousSoftBestR2[own]:
              c.porousSoftBestR2[own] = r2
              c.porousSoftBestB[own] = bIdx
      if useSlab:
        let dCnt = int(c.dbSlab.counts[i])
        let dBase = i * int(c.dbSlab.maxSlab)
        let dLim = min(dCnt, int(c.dbSlab.maxSlab))
        for dk in 0 ..< dLim: findBest(c.dbSlab.slab[dBase + dk])
        if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
          for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): findBest(c.dbSlab.ovIdx[e])
      else:
        for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): findBest(f.scratch.dbIdx[e])
      for s in 0 ..< ns:
        let bBest = c.porousSoftBestB[s]
        if bBest >= 0:
          let sub = int(c.dbSubIdx[bBest])
          let tv = c.softBinds[s].triVerts[sub]
          let bw = c.softBinds[s].baryWeights[sub]
          for k in 0 ..< 3:
            if bw[k] > T(0):
              inc c.porousSoftVertCount[s][tv[k]]

  # Pass 2: canonical ascending-i Citardauq solve per unique (fluid i, porous soft body s)
  for i in 0 ..< nf:
    for s in 0 ..< ns:
      c.porousSoftBestB[s] = -1'i32
      c.porousSoftBestR2[s] = h2
    let xi = f.pos[i]
    template findBest2(bIdx: int32) =
      let b = int(bIdx)
      if c.dbKind[b] == MpKindSoft:
        let own = int(c.dbOwnerIdx[b])
        if own < c.porousSoft.len and c.porousSoft[own].kind != dpkNone:
          let r2 = lengthSq(xi - c.dbPos[b])
          if r2 < c.porousSoftBestR2[own]:
            c.porousSoftBestR2[own] = r2
            c.porousSoftBestB[own] = bIdx
    if useSlab:
      let dCnt = int(c.dbSlab.counts[i])
      let dBase = i * int(c.dbSlab.maxSlab)
      let dLim = min(dCnt, int(c.dbSlab.maxSlab))
      for dk in 0 ..< dLim: findBest2(c.dbSlab.slab[dBase + dk])
      if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
        for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): findBest2(c.dbSlab.ovIdx[e])
    else:
      for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): findBest2(f.scratch.dbIdx[e])

    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let invMi = if f.isMultiphase: f.pInvMass[i] else: f.invParticleMass
    let rho0Rest = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
    let rDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].rheology else: f.cfg.rheology
    let muF = if rDef.viscosity > T(0): rDef.viscosity elif rDef.muMin > T(0): rDef.muMin else: T(1e-3)
    var touchedFluid = false

    for s in 0 ..< ns:
      let bBest = c.porousSoftBestB[s]
      if bBest < 0: continue
      let dDef = c.porousSoft[s]
      let sub = int(c.dbSubIdx[bBest])
      let tv = c.softBinds[s].triVerts[sub]
      let bw = c.softBinds[s].baryWeights[sub]
      var vB = zeroVec3[T]()
      var wSoft = T(0)
      for k in 0 ..< 3:
        let vIdx = tv[k]
        vB = vB + softs[s].vel[vIdx] * bw[k]
        let wv = softs[s].invMass[vIdx]
        if wv > T(0) and bw[k] > T(0):
          let nv = if useJacobi: T(max(1'i32, c.porousSoftVertCount[s][vIdx])) else: T(1)
          wSoft += nv * wv * bw[k] * bw[k]
      let u0 = f.vel[i] - vB
      if lengthSq(u0) <= T(1e-40): continue
      let wEff = invMi + wSoft

      var kScale = T(1)
      if dDef.porosityFeedback != pfkNone and sub < c.softBinds[s].sampleTetIdx.len:
        let ti = int(c.softBinds[s].sampleTetIdx[sub])
        if ti >= 0 and ti < softs[s].tets.len:
          let tet = softs[s].tets[ti]
          let p0 = softs[s].localPos[tet.v[0]]
          let ds = Mat3[T](cols: [
            softs[s].localPos[tet.v[1]] - p0,
            softs[s].localPos[tet.v[2]] - p0,
            softs[s].localPos[tet.v[3]] - p0,
          ])
          let jDet = determinant(ds * tet.dmInv)
          let (_, ks) = evalDeformablePermeabilityScale(
            dDef.porosityFeedback, dDef.porosity0, jDet,
            dDef.holmesMowKappa, dDef.holmesMowM, dDef.porosityMin
          )
          kScale = ks

      var impFluid = zeroVec3[T]()
      if dDef.kind == dpkAnisotropicPorous:
        let k1 = (if dDef.permPrincipal.x > T(0): dDef.permPrincipal.x else: dDef.permeability) * kScale
        let k2 = (if dDef.permPrincipal.y > T(0): dDef.permPrincipal.y else: dDef.permeability) * kScale
        let k3 = (if dDef.permPrincipal.z > T(0): dDef.permPrincipal.z else: dDef.permeability) * kScale
        if rho0Rest <= T(0) or k1 <= T(0) or k2 <= T(0) or k3 <= T(0): continue
        let wMat = SymMat3[T](xx: wEff, yy: wEff, zz: wEff)
        let sol = solveAnisoDarcyForchheimerPrincipal(
          u0, wMat, subDt * mi, dDef.permOrientation, k1, k2, k3, muF / rho0Rest, max(T(0), dDef.forchheimer)
        )
        impFluid = sol.jImp
      else:
        var alphaD = T(0); var betaF = T(0)
        case dDef.kind
        of dpkNone, dpkAnisotropicPorous: discard
        of dpkConstantPorous:
          var dEff = dDef
          dEff.permeability = dDef.permeability * kScale
          let (aD, bF) = evalConstantPorousCoeffs(dEff, muF, rho0Rest)
          alphaD = aD; betaF = bF
        of dpkMushyCarmanKozeny:
          let fl = if f.liquidFrac.len == nf: f.liquidFrac[i] else: T(0)
          alphaD = evalCarmanKozenyAlpha(dDef, fl, rho0Rest)
        if alphaD <= T(0) and betaF <= T(0): continue
        let u1 = solveImplicitDarcyForchheimer(u0, subDt, alphaD, betaF, mi * wEff)
        impFluid = (u1 - u0) * (T(1) / wEff)
      let impSolid = -impFluid
      f.vel[i] = f.vel[i] + impFluid * invMi
      touchedFluid = true
      if useJacobi:
        for k in 0 ..< 3:
          let vIdx = tv[k]
          if softs[s].invMass[vIdx] > T(0) and bw[k] > T(0):
            c.porousSoftVertImp[s][vIdx] = c.porousSoftVertImp[s][vIdx] + impSolid * bw[k]
      else:
        for k in 0 ..< 3:
          let vIdx = tv[k]
          let wv = softs[s].invMass[vIdx]
          if wv > T(0) and bw[k] > T(0):
            softs[s].vel[vIdx] = softs[s].vel[vIdx] + impSolid * (bw[k] * wv)

    if touchedFluid and useSlab:
      f.scratch.velX[i] = f.vel[i].x
      f.scratch.velY[i] = f.vel[i].y
      f.scratch.velZ[i] = f.vel[i].z

  if useJacobi:
    for s in 0 ..< ns:
      if s < c.porousSoft.len and c.porousSoft[s].kind != dpkNone:
        for v in 0 ..< softs[s].vel.len:
          let wv = softs[s].invMass[v]
          if wv > T(0):
            softs[s].vel[v] = softs[s].vel[v] + c.porousSoftVertImp[s][v] * wv

proc applyPorousArtDarcyDrag*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: var PbfFluidSystem[T];
  arts: var openArray[Articulation[T]];
  subDt: T;
  dbCount: int;
  useSlab: bool;
  useJacobi: bool = false;
) =
  ## Two-way porous Darcy-Forchheimer drag between fluid particles and porous Articulation[T] trees.
  ## Pre-flushes pending c.artLinkImp before reading link velocities (Trap 9),
  ## uses nearest-sample (i, a) deduplication, and supports per-articulation-N_a Jacobi
  ## (single O(n_L) ABA flush) as well as exact ABA Gauss-Seidel.
  let nf = f.pos.len
  let na = c.artBinds.len
  if nf == 0 or na == 0 or dbCount == 0 or subDt <= T(0) or not c.hasActivePorousArt():
    return
  if c.porousArtBestB.len != na:
    c.porousArtBestB.setLen(na)
    c.porousArtBestR2.setLen(na)
    c.porousArtCount.setLen(na)
    c.porousArtLinkImp.setLen(na)
  if c.artKDiag.len != na:
    c.artKDiag.setLen(na); c.artKFull.setLen(na); c.artDvBuf.setLen(na); c.artKFresh.setLen(na)
  if c.artLinkImp.len != na:
    c.artLinkImp.setLen(na)

  for a in 0 ..< na:
    let nL = arts[a].links.len
    if c.porousArtLinkImp[a].len != nL: c.porousArtLinkImp[a].setLen(nL)
    if c.artKDiag[a].len != nL: c.artKDiag[a].setLen(nL)
    if c.artKFull[a].len != nL * nL: c.artKFull[a].setLen(nL * nL)
    if c.artDvBuf[a].len != nL: c.artDvBuf[a].setLen(nL)
    if c.artLinkImp[a].len != nL: c.artLinkImp[a].setLen(nL)
    c.porousArtCount[a] = 0'i32
    for l in 0 ..< nL:
      c.porousArtLinkImp[a][l] = zeroSpatialVec[T]()
    if a < c.porousArt.len and c.porousArt[a].kind != dpkNone:
      # Trap 9: Pre-flush any pending c.artLinkImp[a] before reading link velocities
      for l in 0 ..< nL:
        let impL = c.artLinkImp[a][l]
        if lengthSq(impL.ang) > T(0) or lengthSq(impL.lin) > T(0):
          arts[a].applyImpulseFullTree(l, impL)
          c.artLinkImp[a][l] = zeroSpatialVec[T]()
      if not c.artKFresh[a]:
        arts[a].precomputeSpatialInvInertia(c.artKDiag[a], c.artKFull[a], c.artDvBuf[a], computeCrossLinks = false)
        c.artKFresh[a] = true

  let h2 = f.kernel.h2
  if useJacobi:
    # Pass 1: count unique coupled fluid particles N_a per porous articulation a
    for i in 0 ..< nf:
      for a in 0 ..< na:
        c.porousArtBestB[a] = -1'i32
        c.porousArtBestR2[a] = h2
      let xi = f.pos[i]
      template findBestA(bIdx: int32) =
        let b = int(bIdx)
        if c.dbKind[b] == MpKindArt:
          let own = int(c.dbOwnerIdx[b])
          if own < c.porousArt.len and c.porousArt[own].kind != dpkNone:
            let r2 = lengthSq(xi - c.dbPos[b])
            if r2 < c.porousArtBestR2[own]:
              c.porousArtBestR2[own] = r2
              c.porousArtBestB[own] = bIdx
      if useSlab:
        let dCnt = int(c.dbSlab.counts[i])
        let dBase = i * int(c.dbSlab.maxSlab)
        let dLim = min(dCnt, int(c.dbSlab.maxSlab))
        for dk in 0 ..< dLim: findBestA(c.dbSlab.slab[dBase + dk])
        if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
          for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): findBestA(c.dbSlab.ovIdx[e])
      else:
        for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): findBestA(f.scratch.dbIdx[e])
      for a in 0 ..< na:
        if c.porousArtBestB[a] >= 0:
          inc c.porousArtCount[a]

  # Pass 2: canonical ascending-i Citardauq solve per unique (fluid i, porous articulation a)
  for i in 0 ..< nf:
    for a in 0 ..< na:
      c.porousArtBestB[a] = -1'i32
      c.porousArtBestR2[a] = h2
    let xi = f.pos[i]
    template findBestA2(bIdx: int32) =
      let b = int(bIdx)
      if c.dbKind[b] == MpKindArt:
        let own = int(c.dbOwnerIdx[b])
        if own < c.porousArt.len and c.porousArt[own].kind != dpkNone:
          let r2 = lengthSq(xi - c.dbPos[b])
          if r2 < c.porousArtBestR2[own]:
            c.porousArtBestR2[own] = r2
            c.porousArtBestB[own] = bIdx
    if useSlab:
      let dCnt = int(c.dbSlab.counts[i])
      let dBase = i * int(c.dbSlab.maxSlab)
      let dLim = min(dCnt, int(c.dbSlab.maxSlab))
      for dk in 0 ..< dLim: findBestA2(c.dbSlab.slab[dBase + dk])
      if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
        for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): findBestA2(c.dbSlab.ovIdx[e])
    else:
      for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): findBestA2(f.scratch.dbIdx[e])

    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let invMi = if f.isMultiphase: f.pInvMass[i] else: f.invParticleMass
    let rho0Rest = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
    let rDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].rheology else: f.cfg.rheology
    let muF = if rDef.viscosity > T(0): rDef.viscosity elif rDef.muMin > T(0): rDef.muMin else: T(1e-3)
    var touchedFluid = false

    for a in 0 ..< na:
      let bBest = c.porousArtBestB[a]
      if bBest < 0: continue
      let dDef = c.porousArt[a]
      let l = int(c.dbSubIdx[bBest])
      let xW = arts[a].xWorld[l]
      let vB = linkPointVelocityWorld(xW, arts[a].v[l], xi)
      let u0 = f.vel[i] - vB
      let s0 = length(u0)
      if s0 <= T(1e-20): continue
      let scaleN = if useJacobi: T(max(1'i32, c.porousArtCount[a])) else: T(1)

      var impFluid = zeroVec3[T]()
      if dDef.kind == dpkAnisotropicPorous:
        let k1 = if dDef.permPrincipal.x > T(0): dDef.permPrincipal.x else: dDef.permeability
        let k2 = if dDef.permPrincipal.y > T(0): dDef.permPrincipal.y else: dDef.permeability
        let k3 = if dDef.permPrincipal.z > T(0): dDef.permPrincipal.z else: dDef.permeability
        if rho0Rest <= T(0) or k1 <= T(0) or k2 <= T(0) or k3 <= T(0): continue
        let wEx = worldPointWrenchInLink(xW, xi, vec3(T(1), T(0), T(0)))
        let wEy = worldPointWrenchInLink(xW, xi, vec3(T(0), T(1), T(0)))
        let wEz = worldPointWrenchInLink(xW, xi, vec3(T(0), T(0), T(1)))
        let kDiag = c.artKDiag[a][l]
        let wEff = SymMat3[T](
          xx: invMi + scaleN * quadFormMat6(kDiag, wEx),
          xy: scaleN * crossQuadFormMat6(kDiag, wEx, wEy),
          xz: scaleN * crossQuadFormMat6(kDiag, wEx, wEz),
          yy: invMi + scaleN * quadFormMat6(kDiag, wEy),
          yz: scaleN * crossQuadFormMat6(kDiag, wEy, wEz),
          zz: invMi + scaleN * quadFormMat6(kDiag, wEz),
        )
        let qLink = toQuat(transpose(xW.E))
        let qK = dDef.permOrientation
        let qK2 = qK.x * qK.x + qK.y * qK.y + qK.z * qK.z + qK.w * qK.w
        let qWorld = if qK2 <= T(1e-24): qLink else: normalize(qLink * normalize(qK))
        let sol = solveAnisoDarcyForchheimerPrincipal(
          u0, wEff, subDt * mi, qWorld, k1, k2, k3, muF / rho0Rest, max(T(0), dDef.forchheimer)
        )
        impFluid = sol.jImp
      else:
        var alphaD = T(0); var betaF = T(0)
        case dDef.kind
        of dpkNone, dpkAnisotropicPorous: discard
        of dpkConstantPorous:
          let (aD, bF) = evalConstantPorousCoeffs(dDef, muF, rho0Rest)
          alphaD = aD; betaF = bF
        of dpkMushyCarmanKozeny:
          let fl = if f.liquidFrac.len == nf: f.liquidFrac[i] else: T(0)
          alphaD = evalCarmanKozenyAlpha(dDef, fl, rho0Rest)
        if alphaD <= T(0) and betaF <= T(0): continue
        let uh = u0 * (T(1) / s0)
        let wE = worldPointWrenchInLink(xW, xi, uh)
        let kArt = quadFormMat6(c.artKDiag[a][l], wE)
        let wEff = invMi + scaleN * kArt
        let u1 = solveImplicitDarcyForchheimer(u0, subDt, alphaD, betaF, mi * wEff)
        impFluid = (u1 - u0) * (T(1) / wEff)
      let impSolid = -impFluid
      f.vel[i] = f.vel[i] + impFluid * invMi
      touchedFluid = true
      let wrench = worldPointWrenchInLink(xW, xi, impSolid)
      if useJacobi:
        c.porousArtLinkImp[a][l] = c.porousArtLinkImp[a][l] + wrench
      else:
        arts[a].applyImpulseFullTree(l, wrench)

    if touchedFluid and useSlab:
      f.scratch.velX[i] = f.vel[i].x
      f.scratch.velY[i] = f.vel[i].y
      f.scratch.velZ[i] = f.vel[i].z

  if useJacobi:
    for a in 0 ..< na:
      if a < c.porousArt.len and c.porousArt[a].kind != dpkNone:
        for l in 0 ..< arts[a].links.len:
          let impL = c.porousArtLinkImp[a][l]
          if lengthSq(impL.ang) > T(0) or lengthSq(impL.lin) > T(0):
            arts[a].applyImpulseFullTree(l, impL)



type
  SoftRigidFricCtx[T: SomeFloat] = object
    coupler: ptr MultiPhysicsCoupler[T]
    softIdx: int32

proc mpRigidPairFrictionCb[T: SomeFloat](
  ia, ib: int32; muA, muB: T; userPtr: pointer
): T {.nimcall, gcsafe.} =
  let c = cast[ptr MultiPhysicsCoupler[T]](userPtr)
  let rA = if ia >= 0 and int(ia) < c[].denseToRigidBind.len: int(c[].denseToRigidBind[ia]) else: -1
  let rB = if ib >= 0 and int(ib) < c[].denseToRigidBind.len: int(c[].denseToRigidBind[ib]) else: -1
  let hasA = rA >= 0 and rA < c[].rigidThermal.len and c[].rigidThermal[rA].enabled
  let hasB = rB >= 0 and rB < c[].rigidThermal.len and c[].rigidThermal[rB].enabled
  if (hasA and c[].rigidThermal[rA].frictionModel.kind != tfmNone) or
     (hasB and c[].rigidThermal[rB].frictionModel.kind != tfmNone):
    let stA = if hasA: c[].rigidThermal[rA] else: defaultSolidThermal[T]()
    let stB = if hasB: c[].rigidThermal[rB] else: defaultSolidThermal[T]()
    return combineThermalFriction(
      stA.frictionModel, muA, stA.temp, effectiveEffusivity(stA), stA.conductivity,
      stB.frictionModel, muB, stB.temp, effectiveEffusivity(stB), stB.conductivity,
    )
  sqrt(max(T(0), muA * muB))

proc mpSoftRigidPairFrictionCb[T: SomeFloat](
  rigidDenseIdx: int32; softMu, rigidMu: T; userPtr: pointer
): T {.nimcall, gcsafe.} =
  let ctx = cast[ptr SoftRigidFricCtx[T]](userPtr)
  let c = ctx[].coupler
  let sIdx = int(ctx[].softIdx)
  let rIdx = if rigidDenseIdx >= 0 and int(rigidDenseIdx) < c[].denseToRigidBind.len: int(c[].denseToRigidBind[rigidDenseIdx]) else: -1
  let hasS = sIdx >= 0 and sIdx < c[].softThermal.len and c[].softThermal[sIdx].enabled
  let hasR = rIdx >= 0 and rIdx < c[].rigidThermal.len and c[].rigidThermal[rIdx].enabled
  if (hasS and c[].softThermal[sIdx].frictionModel.kind != tfmNone) or
     (hasR and c[].rigidThermal[rIdx].frictionModel.kind != tfmNone):
    let stS = if hasS: c[].softThermal[sIdx] else: defaultSolidThermal[T]()
    let stR = if hasR: c[].rigidThermal[rIdx] else: defaultSolidThermal[T]()
    return combineThermalFriction(
      stS.frictionModel, softMu, stS.temp, effectiveEffusivity(stS), stS.conductivity,
      stR.frictionModel, rigidMu, stR.temp, effectiveEffusivity(stR), stR.conductivity,
    )
  min(softMu, rigidMu)

proc addAcousticProbe*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  probe: AcousticProbe3D[T];
): int {.discardable.} =
  ## Registers a retarded-time far-field monopole acoustic probe on the coupler.
  result = c.acousticProbes.len
  c.acousticProbes.add(probe)


func initAcousticVoxelGrid*[T: SomeFloat](
  nx, ny, nz: int; bMin, bMax: Vec3[T]
): AcousticVoxelGrid[T] =
  let n = max(nx, 0) * max(ny, 0) * max(nz, 0)
  let invDx = vec3(
    T(max(nx, 1)) / max(bMax.x - bMin.x, T(1e-9)),
    T(max(ny, 1)) / max(bMax.y - bMin.y, T(1e-9)),
    T(max(nz, 1)) / max(bMax.z - bMin.z, T(1e-9)),
  )
  AcousticVoxelGrid[T](
    nx: nx, ny: ny, nz: nz, bMin: bMin, bMax: bMax, invDx: invDx,
    alphaV: newSeq[T](n), r0Mean: newSeq[T](n), weightSum: newSeq[T](n),
  )

static:
  doAssert sizeof(AcousticVoxelGrid[float64]) == sizeof(cgFc.FcAcousticVoxelGrid[float64])
  doAssert sizeof(AcousticVoxelGrid[float32]) == sizeof(cgFc.FcAcousticVoxelGrid[float32])
  doAssert offsetOf(AcousticVoxelGrid[float64], bMin) == offsetOf(cgFc.FcAcousticVoxelGrid[float64], bMin)
  doAssert offsetOf(AcousticVoxelGrid[float64], weightSum) == offsetOf(cgFc.FcAcousticVoxelGrid[float64], weightSum)
  doAssert offsetOf(AcousticVoxelGrid[float32], bMin) == offsetOf(cgFc.FcAcousticVoxelGrid[float32], bMin)
  doAssert offsetOf(AcousticVoxelGrid[float32], weightSum) == offsetOf(cgFc.FcAcousticVoxelGrid[float32], weightSum)
  doAssert sizeof(Vec3[float64]) == sizeof(cgFc.FcVec3[float64])
  doAssert sizeof(Vec3[float32]) == sizeof(cgFc.FcVec3[float32])

proc rasterizeBubbleCloudToAcousticGrid*[T: SomeFloat](
  g: var AcousticVoxelGrid[T]; f: PbfFluidSystem[T]
) =
  let nCells = g.nx * g.ny * g.nz
  if nCells <= 0 or g.alphaV.len != nCells: return
  let nf = f.pos.len
  if nf == 0 or f.vaporFrac.len != nf:
    for cid in 0 ..< nCells:
      g.alphaV[cid] = T(0); g.r0Mean[cid] = T(0); g.weightSum[cid] = T(0)
    return
  let cgG = cast[ptr cgFc.FcAcousticVoxelGrid[T]](addr g)
  let pPos = cast[ptr UncheckedArray[cgFc.FcVec3[T]]](unsafeAddr f.pos[0])
  if f.bubbleR0.len == nf:
    cgFc.rasterizeFcBubbleCloudToAcousticGrid(cgG[], pPos.toOpenArray(0, nf - 1), f.vaporFrac, f.bubbleR0)
  else:
    var emptyR0: array[0, T]
    cgFc.rasterizeFcBubbleCloudToAcousticGrid(cgG[], pPos.toOpenArray(0, nf - 1), f.vaporFrac, emptyR0)

func ddaAcousticPath*[T: SomeFloat](
  g: AcousticVoxelGrid[T];
  cfg: BubbleCloudAcousticsDef[T];
  srcPos, probePos: Vec3[T];
  omega: T;
): tuple[tauEff, ampTrans, zProbe: float64] =
  ## Zero-allocation 3D Amanatides-Woo DDA acoustic ray-marching from srcPos to probePos.
  let cL = max(float64(cfg.cL), 1.0)
  let rhoL = max(float64(cfg.rhoL), 1.0)
  let diff = probePos - srcPos
  let dist = sqrt(float64(diff.x)*float64(diff.x) + float64(diff.y)*float64(diff.y) + float64(diff.z)*float64(diff.z))
  if dist <= 1e-12 or g.nx <= 0 or g.ny <= 0 or g.nz <= 0 or g.alphaV.len != g.nx * g.ny * g.nz:
    return (dist / cL, 1.0, rhoL * cL)
  let dirX = float64(diff.x) / dist
  let dirY = float64(diff.y) / dist
  let dirZ = float64(diff.z) / dist
  var tEnter = 0.0
  var tExit = dist
  template clipAxis(o, d, b0, b1: float64) =
    if abs(d) < 1e-15:
      if o < b0 or o > b1: return (dist / cL, 1.0, rhoL * cL)
    else:
      var t0 = (b0 - o) / d
      var t1 = (b1 - o) / d
      if t0 > t1: swap(t0, t1)
      if t0 > tEnter: tEnter = t0
      if t1 < tExit: tExit = t1
  clipAxis(float64(srcPos.x), dirX, float64(g.bMin.x), float64(g.bMax.x))
  clipAxis(float64(srcPos.y), dirY, float64(g.bMin.y), float64(g.bMax.y))
  clipAxis(float64(srcPos.z), dirZ, float64(g.bMin.z), float64(g.bMax.z))
  if tExit <= tEnter:
    return (dist / cL, 1.0, rhoL * cL)
  var tauEff = (tEnter + (dist - tExit)) / cL
  var tauAtt = 0.0
  let pStartX = float64(srcPos.x) + dirX * (tEnter + 1e-9 * (tExit - tEnter))
  let pStartY = float64(srcPos.y) + dirY * (tEnter + 1e-9 * (tExit - tEnter))
  let pStartZ = float64(srcPos.z) + dirZ * (tEnter + 1e-9 * (tExit - tEnter))
  let dx = (float64(g.bMax.x) - float64(g.bMin.x)) / float64(g.nx)
  let dy = (float64(g.bMax.y) - float64(g.bMin.y)) / float64(g.ny)
  let dz = (float64(g.bMax.z) - float64(g.bMin.z)) / float64(g.nz)
  var ix = clamp(int(floor((pStartX - float64(g.bMin.x)) / dx)), 0, g.nx - 1)
  var iy = clamp(int(floor((pStartY - float64(g.bMin.y)) / dy)), 0, g.ny - 1)
  var iz = clamp(int(floor((pStartZ - float64(g.bMin.z)) / dz)), 0, g.nz - 1)
  let stepX = if dirX >= 0.0: 1 else: -1
  let stepY = if dirY >= 0.0: 1 else: -1
  let stepZ = if dirZ >= 0.0: 1 else: -1
  let tDeltaX = if abs(dirX) > 1e-15: dx / abs(dirX) else: 1e30
  let tDeltaY = if abs(dirY) > 1e-15: dy / abs(dirY) else: 1e30
  let tDeltaZ = if abs(dirZ) > 1e-15: dz / abs(dirZ) else: 1e30
  var tMaxX =
    if abs(dirX) > 1e-15:
      let nextB = float64(g.bMin.x) + float64(if stepX > 0: ix + 1 else: ix) * dx
      (nextB - float64(srcPos.x)) / dirX
    else: 1e30
  var tMaxY =
    if abs(dirY) > 1e-15:
      let nextB = float64(g.bMin.y) + float64(if stepY > 0: iy + 1 else: iy) * dy
      (nextB - float64(srcPos.y)) / dirY
    else: 1e30
  var tMaxZ =
    if abs(dirZ) > 1e-15:
      let nextB = float64(g.bMin.z) + float64(if stepZ > 0: iz + 1 else: iz) * dz
      (nextB - float64(srcPos.z)) / dirZ
    else: 1e30
  var tCur = tEnter
  let maxSteps = g.nx + g.ny + g.nz + 4
  for _ in 0 ..< maxSteps:
    if tCur >= tExit - 1e-12: break
    let tNext = min(min(tMaxX, tMaxY), min(tMaxZ, tExit))
    let ds = max(tNext - tCur, 0.0)
    if ds > 0.0:
      let cid = (iz * g.ny + iy) * g.nx + ix
      let aV = g.alphaV[cid]
      if aV > T(0):
        let r0C = if g.r0Mean[cid] > T(0): g.r0Mean[cid] else: T(1e-4)
        let disp = evalBubbleCloudDispersion(cfg, aV, r0C, omega)
        tauEff += ds / max(float64(disp.cPhase), 1.0)
        tauAtt += float64(disp.alphaAtt) * ds
      else:
        tauEff += ds / cL
    tCur = tNext
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      ix += stepX; tMaxX += tDeltaX
      if ix < 0 or ix >= g.nx: break
    elif tMaxY <= tMaxZ:
      iy += stepY; tMaxY += tDeltaY
      if iy < 0 or iy >= g.ny: break
    else:
      iz += stepZ; tMaxZ += tDeltaZ
      if iz < 0 or iz >= g.nz: break
  var zProbe = rhoL * cL
  let px = float64(probePos.x); let py = float64(probePos.y); let pz = float64(probePos.z)
  if px >= float64(g.bMin.x) and px <= float64(g.bMax.x) and
     py >= float64(g.bMin.y) and py <= float64(g.bMax.y) and
     pz >= float64(g.bMin.z) and pz <= float64(g.bMax.z):
    let pix = clamp(int(floor((px - float64(g.bMin.x)) / dx)), 0, g.nx - 1)
    let piy = clamp(int(floor((py - float64(g.bMin.y)) / dy)), 0, g.ny - 1)
    let piz = clamp(int(floor((pz - float64(g.bMin.z)) / dz)), 0, g.nz - 1)
    let pcid = (piz * g.ny + piy) * g.nx + pix
    if g.alphaV[pcid] > T(0):
      let r0P = if g.r0Mean[pcid] > T(0): g.r0Mean[pcid] else: T(1e-4)
      zProbe = float64(evalBubbleCloudDispersion(cfg, g.alphaV[pcid], r0P, omega).zProbe)
  (tauEff, exp(-clamp(tauAtt, 0.0, 700.0)), zProbe)


proc ensureAcousticBandVoxelCache*[T: SomeFloat](
  cache: var AcousticBandVoxelCache[T];
  nx, ny, nz, nBands: int;
  bMin, bMax: Vec3[T];
) =
  ## Slice 36: Lazily allocates flat-SoA multi-band causal dispersion voxel cache
  ## (0 B steady-state allocations once sized).
  let nCells = max(nx, 0) * max(ny, 0) * max(nz, 0)
  let nb = clamp(nBands, 0, MaxAcousticBands)
  let total = nCells * nb
  cache.nx = nx; cache.ny = ny; cache.nz = nz; cache.nBands = nb
  cache.bMin = bMin; cache.bMax = bMax
  cache.invDx = vec3(
    T(max(nx, 1)) / max(bMax.x - bMin.x, T(1e-9)),
    T(max(ny, 1)) / max(bMax.y - bMin.y, T(1e-9)),
    T(max(nz, 1)) / max(bMax.z - bMin.z, T(1e-9)),
  )
  if cache.cellActive.len != nCells: cache.cellActive.setLen(nCells)
  if cache.cArrBand.len != total: cache.cArrBand.setLen(total)
  if cache.alphaBand.len != total: cache.alphaBand.setLen(total)
  if cache.zBand.len != total: cache.zBand.setLen(total)

proc precomputeAcousticBandCache*[T: SomeFloat](
  cache: var AcousticBandVoxelCache[T];
  alphaV, r0Mean: openArray[T];
  bank: AcousticBandBank[T];
  cfg: BubbleCloudAcousticsDef[T];
) =
  ## Slice 36: Evaluates causal Commander-Prosperetti dispersion (c_arr = min(c_ph, c_L))
  ## across all active voxels & bands once per step before multi-band DDA.
  let nCells = cache.nx * cache.ny * cache.nz
  let nb = min(bank.nBands, cache.nBands)
  if nCells <= 0 or nb <= 0: return
  let cL = max(float64(cfg.cL), 1.0)
  let rhoL = max(float64(cfg.rhoL), 1.0)
  let zL = rhoL * cL
  for cid in 0 ..< nCells:
    let aV = alphaV[cid]
    let base = cid * nb
    if float64(aV) <= 1e-12:
      cache.cellActive[cid] = 0'u8
      for b in 0 ..< nb:
        cache.cArrBand[base + b] = T(cL)
        cache.alphaBand[base + b] = T(0)
        cache.zBand[base + b] = T(zL)
    else:
      cache.cellActive[cid] = 1'u8
      let r0 = if r0Mean[cid] > T(0): r0Mean[cid] else: T(1e-4)
      for b in 0 ..< nb:
        let d = evalBubbleCloudDispersion(cfg, aV, r0, bank.omegaRad[b])
        let cArr = min(max(float64(d.cPhase), 1.0), cL)
        cache.cArrBand[base + b] = T(cArr)
        cache.alphaBand[base + b] = T(max(float64(d.alphaAtt), 0.0))
        cache.zBand[base + b] = T(max(float64(d.zProbe), 1.0))

proc ddaAcousticPathMultiBand*[T: SomeFloat](
  cache: AcousticBandVoxelCache[T];
  cfg: BubbleCloudAcousticsDef[T];
  srcPos, probePos: Vec3[T];
  res: var MultiBandPathResult;
) =
  ## Slice 36: Single-pass 3D Amanatides-Woo DDA accumulating causal arrival delay,
  ## optical depth, amplitude transmission, and probe impedance across all bands.
  let cL = max(float64(cfg.cL), 1.0)
  let rhoL = max(float64(cfg.rhoL), 1.0)
  let zL = rhoL * cL
  let nb = cache.nBands
  res.nBands = nb
  let diff = probePos - srcPos
  let dist = sqrt(float64(diff.x)*float64(diff.x) + float64(diff.y)*float64(diff.y) + float64(diff.z)*float64(diff.z))
  let baseTau = dist / cL
  if dist <= 1e-12 or cache.nx <= 0 or cache.ny <= 0 or cache.nz <= 0 or nb <= 0:
    for b in 0 ..< nb:
      res.tauArr[b] = baseTau; res.optDepth[b] = 0.0; res.ampTrans[b] = 1.0; res.zProbe[b] = zL
    return
  let dirX = float64(diff.x) / dist
  let dirY = float64(diff.y) / dist
  let dirZ = float64(diff.z) / dist
  var tEnter = 0.0
  var tExit = dist
  template clipAxis(o, d, b0, b1: float64) =
    if abs(d) < 1e-15:
      if o < b0 or o > b1:
        for b in 0 ..< nb:
          res.tauArr[b] = baseTau; res.optDepth[b] = 0.0; res.ampTrans[b] = 1.0; res.zProbe[b] = zL
        return
    else:
      var t0 = (b0 - o) / d
      var t1 = (b1 - o) / d
      if t0 > t1: swap(t0, t1)
      if t0 > tEnter: tEnter = t0
      if t1 < tExit: tExit = t1
  clipAxis(float64(srcPos.x), dirX, float64(cache.bMin.x), float64(cache.bMax.x))
  clipAxis(float64(srcPos.y), dirY, float64(cache.bMin.y), float64(cache.bMax.y))
  clipAxis(float64(srcPos.z), dirZ, float64(cache.bMin.z), float64(cache.bMax.z))
  if tExit <= tEnter:
    for b in 0 ..< nb:
      res.tauArr[b] = baseTau; res.optDepth[b] = 0.0; res.ampTrans[b] = 1.0; res.zProbe[b] = zL
    return
  let extTau = (tEnter + (dist - tExit)) / cL
  for b in 0 ..< nb:
    res.tauArr[b] = extTau; res.optDepth[b] = 0.0; res.zProbe[b] = zL
  let dx = (float64(cache.bMax.x) - float64(cache.bMin.x)) / float64(cache.nx)
  let dy = (float64(cache.bMax.y) - float64(cache.bMin.y)) / float64(cache.ny)
  let dz = (float64(cache.bMax.z) - float64(cache.bMin.z)) / float64(cache.nz)
  let pStartX = float64(srcPos.x) + dirX * (tEnter + 1e-9 * (tExit - tEnter))
  let pStartY = float64(srcPos.y) + dirY * (tEnter + 1e-9 * (tExit - tEnter))
  let pStartZ = float64(srcPos.z) + dirZ * (tEnter + 1e-9 * (tExit - tEnter))
  var ix = clamp(int(floor((pStartX - float64(cache.bMin.x)) / dx)), 0, cache.nx - 1)
  var iy = clamp(int(floor((pStartY - float64(cache.bMin.y)) / dy)), 0, cache.ny - 1)
  var iz = clamp(int(floor((pStartZ - float64(cache.bMin.z)) / dz)), 0, cache.nz - 1)
  let stepX = if dirX >= 0.0: 1 else: -1
  let stepY = if dirY >= 0.0: 1 else: -1
  let stepZ = if dirZ >= 0.0: 1 else: -1
  let tDeltaX = if abs(dirX) > 1e-15: dx / abs(dirX) else: 1e30
  let tDeltaY = if abs(dirY) > 1e-15: dy / abs(dirY) else: 1e30
  let tDeltaZ = if abs(dirZ) > 1e-15: dz / abs(dirZ) else: 1e30
  var tMaxX =
    if abs(dirX) > 1e-15:
      let nxt = float64(cache.bMin.x) + float64(if stepX > 0: ix + 1 else: ix) * dx
      (nxt - float64(srcPos.x)) / dirX
    else: 1e30
  var tMaxY =
    if abs(dirY) > 1e-15:
      let nxt = float64(cache.bMin.y) + float64(if stepY > 0: iy + 1 else: iy) * dy
      (nxt - float64(srcPos.y)) / dirY
    else: 1e30
  var tMaxZ =
    if abs(dirZ) > 1e-15:
      let nxt = float64(cache.bMin.z) + float64(if stepZ > 0: iz + 1 else: iz) * dz
      (nxt - float64(srcPos.z)) / dirZ
    else: 1e30
  var tCurr = tEnter
  let maxSteps = cache.nx + cache.ny + cache.nz + 4
  for _ in 0 ..< maxSteps:
    if tCurr >= tExit - 1e-12: break
    let tNext = min(min(tMaxX, tMaxY), min(tMaxZ, tExit))
    let ds = max(tNext - tCurr, 0.0)
    let cid = (iz * cache.ny + iy) * cache.nx + ix
    if cache.cellActive[cid] == 0'u8:
      let dTau = ds / cL
      for b in 0 ..< nb: res.tauArr[b] += dTau
    else:
      let base = cid * nb
      for b in 0 ..< nb:
        res.tauArr[b] += ds / max(float64(cache.cArrBand[base + b]), 1.0)
        res.optDepth[b] += max(float64(cache.alphaBand[base + b]), 0.0) * ds
    tCurr = tNext
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      tMaxX += tDeltaX; ix += stepX
      if ix < 0 or ix >= cache.nx: break
    elif tMaxY <= tMaxZ:
      tMaxY += tDeltaY; iy += stepY
      if iy < 0 or iy >= cache.ny: break
    else:
      tMaxZ += tDeltaZ; iz += stepZ
      if iz < 0 or iz >= cache.nz: break
  if probePos.x >= cache.bMin.x and probePos.x <= cache.bMax.x and
     probePos.y >= cache.bMin.y and probePos.y <= cache.bMax.y and
     probePos.z >= cache.bMin.z and probePos.z <= cache.bMax.z:
    let pix = clamp(int(floor((float64(probePos.x) - float64(cache.bMin.x)) / dx)), 0, cache.nx - 1)
    let piy = clamp(int(floor((float64(probePos.y) - float64(cache.bMin.y)) / dy)), 0, cache.ny - 1)
    let piz = clamp(int(floor((float64(probePos.z) - float64(cache.bMin.z)) / dz)), 0, cache.nz - 1)
    let pcid = (piz * cache.ny + piy) * cache.nx + pix
    if cache.cellActive[pcid] != 0'u8:
      let pbase = pcid * nb
      for b in 0 ..< nb: res.zProbe[b] = float64(cache.zBand[pbase + b])
  for b in 0 ..< nb:
    res.ampTrans[b] = exp(-min(res.optDepth[b], 700.0))

proc setAcousticBandBank*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  bank: AcousticBandBank[T];
  weights: openArray[float64] = [];
) =
  ## Configures broadband multi-band acoustic ray-marching on `MultiPhysicsCoupler`.
  ## If `weights` is empty or sums to <= 0, per-particle Blake (1986) Minnaert
  ## cavitation weights are computed automatically during probe deposition.
  c.acousticBandBank = bank
  for b in 0 ..< MaxAcousticBands: c.acousticBandWeights[b] = 0.0
  let nb = clamp(bank.nBands, 0, MaxAcousticBands)
  if weights.len > 0 and nb > 0:
    var wSum = 0.0
    let nCopy = min(nb, weights.len)
    for b in 0 ..< nCopy:
      let w = max(weights[b], 0.0)
      c.acousticBandWeights[b] = w
      wSum += w
    if wSum > 1e-30:
      let inv = 1.0 / wSum
      for b in 0 ..< nCopy: c.acousticBandWeights[b] *= inv


func defaultAcousticEnclosure*[T: SomeFloat](enabled = false): AcousticEnclosure3D[T] {.inline.} =
  AcousticEnclosure3D[T](
    enabled: enabled,
    maxIsmOrder: 2,
    enableDiffuseTail: true,
    useCloudForIsm: true,
  )

proc configureAcousticEnclosure*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  enc: AcousticEnclosure3D[T];
) =
  c.acousticEnclosure = enc
  c.probeReverbTanks.setLen(0)

func computeMeanCloudBandAttenuation*[T: SomeFloat](
  cache: AcousticBandVoxelCache[T];
  mAttenOut: var openArray[float64];
) =
  cgFc.computeMeanFcCloudBandAttenuationArrays(
    cache.nx, cache.ny, cache.nz, cache.nBands,
    cache.cellActive, cache.alphaBand, mAttenOut,
  )

proc ddaAcousticPathMultiSegment*[T: SomeFloat](
  cache: AcousticBandVoxelCache[T];
  cfg: BubbleCloudAcousticsDef[T];
  pts: openArray[Vec3[T]];
  nPts: int;
  res: var MultiBandPathResult;
) =
  ## Slice 37 (Trap 4): Marches a piecewise-linear interior reflection path
  ## P_0 -> P_1 -> ... -> P_{nPts-1} inside [bMin, bMax] through AcousticBandVoxelCache,
  ## summing arrival times and optical depths across all legs and sampling zProbe at P_{nPts-1}.
  let cLSafe = max(float64(cfg.cL), 1.0)
  let zL = max(float64(cfg.rhoL), 1.0) * cLSafe
  let nb = min(cache.nBands, MaxAcousticBands)
  res.nBands = nb
  for b in 0 ..< nb:
    res.tauArr[b] = 0.0
    res.optDepth[b] = 0.0
    res.ampTrans[b] = 1.0
    res.zProbe[b] = zL
  let nUse = min(nPts, pts.len)
  if nUse < 2 or nb <= 0:
    return
  var legRes: MultiBandPathResult
  for k in 0 ..< (nUse - 1):
    ddaAcousticPathMultiBand(cache, cfg, pts[k], pts[k + 1], legRes)
    for b in 0 ..< nb:
      res.tauArr[b] += legRes.tauArr[b]
      res.optDepth[b] += legRes.optDepth[b]
      if k == nUse - 2:
        res.zProbe[b] = legRes.zProbe[b]
  for b in 0 ..< nb:
    res.ampTrans[b] = exp(-min(res.optDepth[b], 700.0))

proc drainProbeDiffuseTanks*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  targetBin: int64;
) =
  ## Slice 37 (Trap 6): Monotonically drains each probe's DiffuseReverbTank up to
  ## targetBin into AcousticProbe3D via depositDiffuseEnergyBin with zero double-counting.
  let nP = min(c.acousticProbes.len, c.probeReverbTanks.len)
  for pIdx in 0 ..< nP:
    let startBin = max(c.acousticProbes[pIdx].baseBin, c.probeReverbTanks[pIdx].lastDrainedBin + 1)
    if targetBin < startBin: continue
    let nb = min(c.probeReverbTanks[pIdx].nBands, MaxAcousticProbeBands)
    for binIdx in startBin .. targetBin:
      for b in 0 ..< nb:
        let dSel = stepDiffuseTankBin(c.probeReverbTanks[pIdx], b)
        if dSel > 0.0:
          depositDiffuseEnergyBin(c.acousticProbes[pIdx], binIdx, b, dSel)
    c.probeReverbTanks[pIdx].lastDrainedBin = targetBin

proc depositCavitationAcousticProbes*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: PbfFluidSystem[T];
) =
  ## Slice 33/35/36: Dedicated acoustic probe deposition pass over ALL particles
  ## with non-zero signed monopole impulse, acoustic energy, or peak source.
  ## - When c.acousticBandBank.nBands > 0: routes through broadband multi-band
  ##   DDA (if bubbleCloudAcoustics + acousticGrid are active) or unattenuated
  ##   multi-band spreading + depositMultiBandMonopoleEvent.
  ## - Otherwise: preserves 100% existing Slice 33/35 single-carrier path.
  let nf = f.pos.len
  if nf == 0 or c.acousticProbes.len == 0 or not f.hasActiveCavitation():
    return
  if f.cavAcImpulseSigned.len != nf or f.cavEAcoustic.len != nf or f.cavSPeak.len != nf or f.cavTPeakRel.len != nf:
    return
  let useCloud = f.hasActiveBubbleCloudAcoustics() and
    c.acousticGrid.nx > 0 and c.acousticGrid.ny > 0 and c.acousticGrid.nz > 0
  let useBroadband = c.acousticBandBank.nBands > 0
  var activeCloudCfg = f.cfg.bubbleCloudAcoustics
  if useCloud:
    rasterizeBubbleCloudToAcousticGrid(c.acousticGrid, f)
    if useBroadband:
      if not activeCloudCfg.enabled and f.isMultiphase and f.phases.len > 0:
        for p in 0 ..< f.phases.len:
          if f.phases[p].bubbleCloudAcoustics.enabled:
            activeCloudCfg = f.phases[p].bubbleCloudAcoustics
            break
      ensureAcousticBandVoxelCache(
        c.acousticBandCache, c.acousticGrid.nx, c.acousticGrid.ny, c.acousticGrid.nz,
        c.acousticBandBank.nBands, c.acousticGrid.bMin, c.acousticGrid.bMax,
      )
      precomputeAcousticBandCache(
        c.acousticBandCache, c.acousticGrid.alphaV, c.acousticGrid.r0Mean,
        c.acousticBandBank, activeCloudCfg,
      )
  var hasUserWeights = false
  if useBroadband:
    var wSum = 0.0
    for b in 0 ..< c.acousticBandBank.nBands: wSum += max(c.acousticBandWeights[b], 0.0)
    hasUserWeights = wSum > 1e-30

  if c.acousticEnclosure.enabled:
    # Slice 37: Reverberant enclosure acoustics (broadband OR synthesized 1-band carrier, Trap 5)
    let nBands = if useBroadband: clamp(c.acousticBandBank.nBands, 1, MaxReverbBands) else: 1
    let maxOrder = clamp(c.acousticEnclosure.maxIsmOrder, 0, MaxIsmOrder)
    var mAttenArr: array[MaxReverbBands, float64]
    if useCloud and useBroadband:
      computeMeanCloudBandAttenuation(c.acousticBandCache, mAttenArr)
    let cDefault = if f.cfg.cavitation.enabled: max(float64(f.cfg.cavitation.soundSpeedL), 1.0) else: 1482.0
    let rhoDefault = if f.cfg.cavitation.enabled: max(float64(f.cfg.cavitation.rhoL), 1.0) else: 998.0
    var cArr, zArr: array[MaxReverbBands, float64]
    for b in 0 ..< nBands:
      cArr[b] = cDefault
      zArr[b] = rhoDefault * cDefault
    let revMet = computeShoeboxReverbMetrics(c.acousticEnclosure.shoebox, nBands, cArr, zArr, mAttenArr)
    if c.acousticEnclosure.enableDiffuseTail:
      if c.probeReverbTanks.len != c.acousticProbes.len:
        c.probeReverbTanks.setLen(c.acousticProbes.len)
        for pIdx in 0 ..< c.acousticProbes.len:
          c.probeReverbTanks[pIdx] = initDiffuseReverbTank(nBands, revMet.gammaDecay, c.acousticProbes[pIdx].dtBin)
      else:
        for pIdx in 0 ..< c.acousticProbes.len:
          c.probeReverbTanks[pIdx].nBands = nBands
          let dtB = max(c.acousticProbes[pIdx].dtBin, 1e-12)
          c.probeReverbTanks[pIdx].dtBin = dtB
          for b in 0 ..< nBands:
            c.probeReverbTanks[pIdx].decayFactor[b] = exp(-max(revMet.gammaDecay[b], 0.0) * dtB)

    let bMinV = toVec3(c.acousticEnclosure.shoebox.bMin)
    let bMaxV = toVec3(c.acousticEnclosure.shoebox.bMax)
    var foldedPts: array[MaxFoldedWaypoints, Vec3[T]]
    for i in 0 ..< nf:
      let impS = float64(f.cavAcImpulseSigned[i])
      let eAc = float64(f.cavEAcoustic[i])
      let sPk = float64(f.cavSPeak[i])
      if impS == 0.0 and eAc <= 0.0 and sPk <= 0.0:
        continue
      let cav =
        if f.isMultiphase and f.phases.len > 0 and f.phaseId.len == nf:
          f.phases[int(f.phaseId[i])].cavitation
        else:
          f.cfg.cavitation
      if not cav.enabled:
        continue
      let tEmit = c.simTime + float64(f.cavTPeakRel[i])
      let cSound = max(float64(cav.soundSpeedL), 1.0)
      let rhoL = max(float64(cav.rhoL), 1.0)
      let z0 = rhoL * cSound
      let srcPos = f.pos[i]
      var weights: array[MaxAcousticBands, float64]
      if useBroadband:
        if hasUserWeights:
          for b in 0 ..< nBands: weights[b] = c.acousticBandWeights[b]
        else:
          let r0B =
            if f.bubbleR0.len == nf and float64(f.bubbleR0[i]) > 1e-9: float64(f.bubbleR0[i])
            else: 1e-4
          evalCavitationBandWeights(c.acousticBandBank, r0B, float64(cav.pRef), rhoL, float64(cav.gammaGas), weights)
      else:
        weights[0] = 1.0
      let cloudCfg = if useCloud: f.bubbleCloudAcousticsDefOf(i) else: activeCloudCfg
      let useCloudForI = useCloud and useBroadband and cloudCfg.enabled
      var pathRes: MultiBandPathResult
      var ampSigned: array[MaxReverbBands, float64]
      var specSel: array[MaxReverbBands, float64]
      var zAtProbe: array[MaxReverbBands, float64]
      for pIdx in 0 ..< c.acousticProbes.len:
        let pPos = vec3(c.acousticProbes[pIdx].pos.x, c.acousticProbes[pIdx].pos.y, c.acousticProbes[pIdx].pos.z)
        for b in 0 ..< nBands:
          specSel[b] = 0.0
          zAtProbe[b] = z0
        for nx in -maxOrder .. maxOrder:
          let remY = maxOrder - abs(nx)
          for ny in -remY .. remY:
            let remZ = remY - abs(ny)
            for nz in -remZ .. remZ:
              let ord = abs(nx) + abs(ny) + abs(nz)
              let sImgX = mirrorCoord1D(float64(srcPos.x), float64(bMinV.x), float64(bMaxV.x), nx)
              let sImgY = mirrorCoord1D(float64(srcPos.y), float64(bMinV.y), float64(bMaxV.y), ny)
              let sImgZ = mirrorCoord1D(float64(srcPos.z), float64(bMinV.z), float64(bMaxV.z), nz)
              let dx = float64(pPos.x) - sImgX
              let dy = float64(pPos.y) - sImgY
              let dz = float64(pPos.z) - sImgZ
              let pathDist = sqrt(dx * dx + dy * dy + dz * dz)
              let invD = if pathDist > 1e-12: 1.0 / pathDist else: 0.0
              let cosX = abs(dx) * invD
              let cosY = abs(dy) * invD
              let cosZ = abs(dz) * invD
              let bx = countFaceBounces1D(nx)
              let by = countFaceBounces1D(ny)
              let bz = countFaceBounces1D(nz)
              let needFolded = (c.acousticEnclosure.baffles.len > 0) or (useCloudForI and (ord == 0 or c.acousticEnclosure.useCloudForIsm))
              var nPts = 2
              if needFolded:
                nPts = buildShoeboxFoldedPath(srcPos, pPos, bMinV, bMaxV, nx, ny, nz, foldedPts)
              var blocked = false
              if c.acousticEnclosure.baffles.len > 0:
                for leg in 0 ..< (nPts - 1):
                  for baf in c.acousticEnclosure.baffles:
                    var tH = 0.0
                    var pH: Vec3[T]
                    if rayIntersectsQuadPatch(foldedPts[leg], foldedPts[leg + 1], baf, tH, pH):
                      blocked = true
                      break
                  if blocked: break
              if blocked: continue
              if useCloudForI and (ord == 0 or c.acousticEnclosure.useCloudForIsm):
                ddaAcousticPathMultiSegment(c.acousticBandCache, cloudCfg, foldedPts, nPts, pathRes)
              else:
                let tau = pathDist / cSound
                pathRes.nBands = nBands
                for b in 0 ..< nBands:
                  pathRes.tauArr[b] = tau; pathRes.optDepth[b] = 0.0
                  pathRes.ampTrans[b] = 1.0; pathRes.zProbe[b] = z0
              let rEff = max(pathDist, c.acousticProbes[pIdx].rMin)
              let inv4piR2 = 1.0 / (4.0 * PI * rEff * rEff)
              for b in 0 ..< nBands:
                var rProd = 1.0
                if bx.nMin > 0:
                  let rf = evalWallPressureRefl(c.acousticEnclosure.shoebox.faces[0], b, cosX, z0).rSpec
                  for _ in 0 ..< bx.nMin: rProd *= rf
                if bx.nMax > 0:
                  let rf = evalWallPressureRefl(c.acousticEnclosure.shoebox.faces[1], b, cosX, z0).rSpec
                  for _ in 0 ..< bx.nMax: rProd *= rf
                if by.nMin > 0:
                  let rf = evalWallPressureRefl(c.acousticEnclosure.shoebox.faces[2], b, cosY, z0).rSpec
                  for _ in 0 ..< by.nMin: rProd *= rf
                if by.nMax > 0:
                  let rf = evalWallPressureRefl(c.acousticEnclosure.shoebox.faces[3], b, cosY, z0).rSpec
                  for _ in 0 ..< by.nMax: rProd *= rf
                if bz.nMin > 0:
                  let rf = evalWallPressureRefl(c.acousticEnclosure.shoebox.faces[4], b, cosZ, z0).rSpec
                  for _ in 0 ..< bz.nMin: rProd *= rf
                if bz.nMax > 0:
                  let rf = evalWallPressureRefl(c.acousticEnclosure.shoebox.faces[5], b, cosZ, z0).rSpec
                  for _ in 0 ..< bz.nMax: rProd *= rf
                ampSigned[b] = clamp(rProd * pathRes.ampTrans[b], -1.0, 1.0)
                if ord == 0:
                  zAtProbe[b] = pathRes.zProbe[b]
                elif eAc > 0.0 and weights[b] > 0.0:
                  specSel[b] += pathRes.zProbe[b] * inv4piR2 * (ampSigned[b] * ampSigned[b]) * (weights[b] * eAc)
              depositReflectedMultiBandEvent(
                c.acousticProbes[pIdx], pathDist, tEmit, nBands,
                pathRes.tauArr, ampSigned, pathRes.zProbe, weights, impS, eAc, sPk,
              )
        if c.acousticEnclosure.enableDiffuseTail and eAc > 0.0:
          for b in 0 ..< nBands:
            if weights[b] <= 0.0 or revMet.roomConst[b] >= 1e29: continue
            let revSel = (4.0 * zAtProbe[b] / max(revMet.roomConst[b], 1e-12)) * (weights[b] * eAc)
            let diffSel = max(0.0, revSel - specSel[b])
            if diffSel > 0.0:
              injectDiffuseEnergy(c.probeReverbTanks[pIdx], b, diffSel)
    if c.acousticEnclosure.enableDiffuseTail:
      for pIdx in 0 ..< c.acousticProbes.len:
        let curBin = int64(floor(c.simTime / max(c.acousticProbes[pIdx].dtBin, 1e-12)))
        let startBin = max(c.acousticProbes[pIdx].baseBin, c.probeReverbTanks[pIdx].lastDrainedBin + 1)
        if curBin >= startBin:
          for binIdx in startBin .. curBin:
            for b in 0 ..< nBands:
              let dSel = stepDiffuseTankBin(c.probeReverbTanks[pIdx], b)
              if dSel > 0.0:
                depositDiffuseEnergyBin(c.acousticProbes[pIdx], binIdx, b, dSel)
          c.probeReverbTanks[pIdx].lastDrainedBin = curBin
    return

  for i in 0 ..< nf:
    let impS = float64(f.cavAcImpulseSigned[i])
    let eAc = float64(f.cavEAcoustic[i])
    let sPk = float64(f.cavSPeak[i])
    if impS == 0.0 and eAc <= 0.0 and sPk <= 0.0:
      continue
    let cav =
      if f.isMultiphase and f.phases.len > 0 and f.phaseId.len == nf:
        f.phases[int(f.phaseId[i])].cavitation
      else:
        f.cfg.cavitation
    if not cav.enabled:
      continue
    let tEmit = c.simTime + float64(f.cavTPeakRel[i])
    let cSound = float64(cav.soundSpeedL)
    let rhoL = float64(cav.rhoL)
    let srcPos = f.pos[i]
    if useBroadband:
      var weights: array[MaxAcousticBands, float64]
      if hasUserWeights:
        for b in 0 ..< c.acousticBandBank.nBands: weights[b] = c.acousticBandWeights[b]
      else:
        let r0B =
          if f.bubbleR0.len == nf and float64(f.bubbleR0[i]) > 1e-9: float64(f.bubbleR0[i])
          else: 1e-4
        evalCavitationBandWeights(c.acousticBandBank, r0B, float64(cav.pRef), rhoL, float64(cav.gammaGas), weights)
      let cloudCfg = if useCloud: f.bubbleCloudAcousticsDefOf(i) else: activeCloudCfg
      let useCloudForI = useCloud and cloudCfg.enabled
      var pathRes: MultiBandPathResult
      for pIdx in 0 ..< c.acousticProbes.len:
        let pPos = vec3(c.acousticProbes[pIdx].pos.x, c.acousticProbes[pIdx].pos.y, c.acousticProbes[pIdx].pos.z)
        if useCloudForI:
          ddaAcousticPathMultiBand(c.acousticBandCache, cloudCfg, srcPos, pPos, pathRes)
        else:
          let dist = float64(length(pPos - srcPos))
          let tau = if cSound > 0.0: dist / cSound else: 0.0
          let z0 = rhoL * cSound
          pathRes.nBands = c.acousticBandBank.nBands
          for b in 0 ..< pathRes.nBands:
            pathRes.tauArr[b] = tau; pathRes.optDepth[b] = 0.0
            pathRes.ampTrans[b] = 1.0; pathRes.zProbe[b] = z0
        depositMultiBandMonopoleEvent(
          c.acousticProbes[pIdx], srcPos, tEmit, pathRes.nBands,
          pathRes.tauArr, pathRes.ampTrans, pathRes.zProbe, weights, impS, eAc, sPk,
        )
      continue
    if useCloud:
      let cloudCfg = f.bubbleCloudAcousticsDefOf(i)
      if cloudCfg.enabled:
        let omega = T(2.0 * PI * float64(cloudCfg.fCenterHz))
        for pIdx in 0 ..< c.acousticProbes.len:
          let pPos = vec3(c.acousticProbes[pIdx].pos.x, c.acousticProbes[pIdx].pos.y, c.acousticProbes[pIdx].pos.z)
          let (tauEff, ampTrans, zProbe) = ddaAcousticPath(c.acousticGrid, cloudCfg, srcPos, pPos, omega)
          depositAttenuatedMonopoleEvent(c.acousticProbes[pIdx], srcPos, tEmit, tauEff, ampTrans, zProbe, impS, eAc, sPk)
        continue
    for pIdx in 0 ..< c.acousticProbes.len:
      depositMonopoleEvent(c.acousticProbes[pIdx], srcPos, tEmit, cSound, rhoL, impS, eAc, sPk)

func couplerHasActiveCavitationErosion[T: SomeFloat](c: MultiPhysicsCoupler[T]): bool {.inline.} =
  for st in c.rigidThermal:
    if st.cavErosionDef.enabled: return true
  for st in c.softThermal:
    if st.cavErosionDef.enabled: return true
  for artTh in c.artLinkThermal:
    for st in artTh:
      if st.cavErosionDef.enabled: return true
  false

proc applyCavitationErosion*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: PbfFluidSystem[T];
  softs: openArray[SoftBody[T]];
  dbCount: int;
  useSlab: bool;
) =
  ## Slice 33 (Trap 3): Schenke-conservative solid-angle projection of cavitation acoustic
  ## collapse energy onto ALL nearby boundaries — including static & kinematic rigid walls,
  ## dynamic rigid bodies, soft bodies, and articulated links — with zero velocity impulses
  ## applied to static walls. Guarantees sum(phi_b) <= 1 unconditionally.
  let nf = f.pos.len
  if nf == 0 or dbCount <= 0 or not f.hasActiveCavitation():
    return
  if not couplerHasActiveCavitationErosion(c):
    return
  if f.cavEAcoustic.len != nf or f.cavSPeak.len != nf:
    return
  let h2 = f.kernel.h2
  let slabOk = useSlab and c.dbSlab.active and c.dbSlab.counts.len >= nf
  let csrOk = (not slabOk) and f.scratch.dbOff.len == nf + 1
  if not (slabOk or csrOk):
    return

  const invFourPi = 1.0 / (4.0 * PI)
  for i in 0 ..< nf:
    let eAc = float64(f.cavEAcoustic[i])
    let sPk = float64(f.cavSPeak[i])
    if eAc <= 0.0 or sPk <= 0.0:
      continue
    let cav =
      if f.isMultiphase and f.phases.len > 0 and f.phaseId.len == nf:
        f.phases[int(f.phaseId[i])].cavitation
      else:
        f.cfg.cavitation
    if not cav.enabled:
      continue
    let xi = f.pos[i]
    let rI = if f.bubbleR.len == nf: f.bubbleR[i] else: T(0)
    let rFloor = float64(max(rI, cav.rStandoffMin))

    # Pass 1: accumulate Schenke solid-angle weights omega_b = A_b * cosTheta / (4*pi*r_eff^2)
    var omegaTot = 0.0
    template evalOmegaB(b: int; d: Vec3[T]; r2: T): tuple[omega, rEff: float64] =
      let dLen = sqrt(float64(r2))
      let rEff = max(dLen, rFloor)
      let psi = max(float64(c.dbPsi[b]), 0.0)
      var om = 0.0
      if psi > 0.0:
        let areaB = pow(psi, 2.0 / 3.0)
        var cosT = 1.0
        if c.dbKind[b] == MpKindSoft:
          let own = int(c.dbOwnerIdx[b])
          let sub = int(c.dbSubIdx[b])
          let tv = c.softBinds[own].triVerts[sub]
          let e1 = softs[own].localPos[tv[1]] - softs[own].localPos[tv[0]]
          let e2 = softs[own].localPos[tv[2]] - softs[own].localPos[tv[0]]
          let nRaw = cross(e1, e2)
          let nLen2 = float64(lengthSq(nRaw))
          if nLen2 > 1e-24:
            let invN = 1.0 / sqrt(nLen2)
            let dDotN = float64(dot(d, nRaw)) * invN / dLen
            cosT = clamp(abs(dDotN), 0.0, 1.0)
        om = areaB * cosT * invFourPi / (rEff * rEff)
      (om, rEff)

    template pass1Er(bIdx: int32) =
      let b = int(bIdx)
      let d = c.dbPos[b] - xi
      let r2 = lengthSq(d)
      if r2 < h2 and r2 > T(1e-24):
        let (om, _) = evalOmegaB(b, d, r2)
        omegaTot += om

    if slabOk:
      let dCnt = int(c.dbSlab.counts[i])
      let dBase = i * int(c.dbSlab.maxSlab)
      let dLim = min(dCnt, int(c.dbSlab.maxSlab))
      for dk in 0 ..< dLim: pass1Er(c.dbSlab.slab[dBase + dk])
      if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
        for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): pass1Er(c.dbSlab.ovIdx[e])
    else:
      for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): pass1Er(f.scratch.dbIdx[e])
    if omegaTot <= 0.0:
      continue

    let scale = min(1.0, 1.0 / omegaTot)

    # Pass 2: deposit focused energy into Franc 2-stage erosion accumulators
    template pass2Er(bIdx: int32) =
      let b = int(bIdx)
      let d = c.dbPos[b] - xi
      let r2 = lengthSq(d)
      if r2 < h2 and r2 > T(1e-24):
        let (om, rEff) = evalOmegaB(b, d, r2)
        if om > 0.0:
          let phiB = scale * om
          let eFoc = T(eAc * phiB)
          let pPk = T(sPk / rEff)
          let kind = c.dbKind[b]
          let own = int(c.dbOwnerIdx[b])
          if kind == MpKindRigid:
            if own < c.rigidThermal.len and c.rigidThermal[own].cavErosionDef.enabled:
              accumulateCavitationErosion(c.rigidThermal[own].cavErosionDef, c.rigidThermal[own].cavErosion, eFoc, pPk)
          elif kind == MpKindSoft:
            if own < c.softThermal.len and c.softThermal[own].cavErosionDef.enabled:
              accumulateCavitationErosion(c.softThermal[own].cavErosionDef, c.softThermal[own].cavErosion, eFoc, pPk)
          else:
            let sub = int(c.dbSubIdx[b])
            if own < c.artLinkThermal.len and sub < c.artLinkThermal[own].len and c.artLinkThermal[own][sub].cavErosionDef.enabled:
              accumulateCavitationErosion(c.artLinkThermal[own][sub].cavErosionDef, c.artLinkThermal[own][sub].cavErosion, eFoc, pPk)

    if slabOk:
      let dCnt = int(c.dbSlab.counts[i])
      let dBase = i * int(c.dbSlab.maxSlab)
      let dLim = min(dCnt, int(c.dbSlab.maxSlab))
      for dk in 0 ..< dLim: pass2Er(c.dbSlab.slab[dBase + dk])
      if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
        for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): pass2Er(c.dbSlab.ovIdx[e])
    else:
      for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): pass2Er(f.scratch.dbIdx[e])

proc applyCoupledCavitationImpulse*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: var PbfFluidSystem[T];
  w: var PhysicsWorld[T];
  softs: var openArray[SoftBody[T]];
  arts: var openArray[Articulation[T]];
  dbCount: int;
  useSlab: bool;
) =
  ## Slice 31: resolution-independent, energy-budgeted central cavitation collapse impulse
  ## coupling (Trap 6). For each cavitating fluid particle i with telescoping acoustic impulse
  ## `cavAcImpulse[i] > 0`, Pass 1 sums weights w_b = psi_b / r_eff over nearby dynamic boundary
  ## samples b and finds r_min_eff; the total impulse J_tot = (I_ac / r_min_eff) * A_eff is capped
  ## by J_cap = sqrt(2 * eta_ac * E_avail / invM_sys). Pass 2 distributes (w_b / W_sum) * J_tot
  ## equally and oppositely (central) to fluid particle i and boundary sample b, accumulating
  ## rigid/articulated reactions into c.rLinImp / c.rAngImp / c.artLinkImp for the canonical
  ## end-of-substep flush (after pre-flushing nothing: pending impulses are preserved).
  ## Canonical ascending-i / neighbor order keeps S == T1 == T4 == T8 bitwise determinism.
  let nf = f.pos.len
  if nf == 0 or dbCount <= 0 or not f.hasActiveCavitation():
    return
  if f.cavAcImpulse.len != nf or f.cavEAvail.len != nf:
    return
  let h2 = f.kernel.h2
  let sp = f.cfg.particleSpacing
  let aEff = sp * sp
  let slabOk = useSlab and c.dbSlab.active and c.dbSlab.counts.len >= nf
  let csrOk = (not slabOk) and f.scratch.dbOff.len == nf + 1
  if not (slabOk or csrOk):
    return

  for i in 0 ..< nf:
    let iAc = f.cavAcImpulse[i]
    if iAc <= T(0):
      continue
    let cav = if f.isMultiphase and f.phases.len > 0 and f.phaseId.len == nf:
        f.phases[int(f.phaseId[i])].cavitation
      else:
        f.cfg.cavitation
    if not cav.enabled:
      continue
    let xi = f.pos[i]
    let rI = if f.bubbleR.len == nf: f.bubbleR[i] else: T(0)
    let rFloor = max(rI, cav.rStandoffMin)

    # Pass 1: weights
    var wSum = T(0)
    var rMinEff = T(1e30)
    var invMSolid = T(0)
    template pass1(bIdx: int32) =
      let b = int(bIdx)
      let d = c.dbPos[b] - xi
      let r2 = lengthSq(d)
      if r2 < h2 and r2 > T(1e-24):
        let kind = c.dbKind[b]
        let own = int(c.dbOwnerIdx[b])
        var dyn = true
        if kind == MpKindRigid:
          dyn = c.rViews[own].isDyn
        if dyn:
          let rEff = max(sqrt(r2), rFloor)
          let wb = max(c.dbPsi[b], T(0)) / rEff
          if wb > T(0):
            wSum += wb
            if rEff < rMinEff: rMinEff = rEff
            if kind == MpKindRigid:
              invMSolid = max(invMSolid, c.rViews[own].invMass)
    if slabOk:
      let dCnt = int(c.dbSlab.counts[i])
      let dBase = i * int(c.dbSlab.maxSlab)
      let dLim = min(dCnt, int(c.dbSlab.maxSlab))
      for dk in 0 ..< dLim: pass1(c.dbSlab.slab[dBase + dk])
      if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
        for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): pass1(c.dbSlab.ovIdx[e])
    else:
      for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): pass1(f.scratch.dbIdx[e])
    if wSum <= T(0):
      continue

    let invMi = if f.isMultiphase and f.pInvMass.len == nf: f.pInvMass[i] else: f.invParticleMass
    var jTot = (iAc / max(rMinEff, T(1e-12))) * aEff
    let invMSys = invMi + invMSolid
    let eAv = max(f.cavEAvail[i], T(0))
    if invMSys > T(0):
      let jCap = sqrt(max(T(0), T(2) * cav.etaAcoustic * eAv / invMSys))
      if jTot > jCap: jTot = jCap
    if jTot <= T(0):
      continue

    # Pass 2: distribute
    template pass2(bIdx: int32) =
      let b = int(bIdx)
      let xb = c.dbPos[b]
      let d = xb - xi
      let r2 = lengthSq(d)
      if r2 < h2 and r2 > T(1e-24):
        let kind = c.dbKind[b]
        let own = int(c.dbOwnerIdx[b])
        let sub = int(c.dbSubIdx[b])
        var dyn = true
        if kind == MpKindRigid:
          dyn = c.rViews[own].isDyn
        if dyn:
          let dLen = sqrt(r2)
          let rEff = max(dLen, rFloor)
          let wb = max(c.dbPsi[b], T(0)) / rEff
          if wb > T(0):
            let frac = wb / wSum
            let jVec = d * (jTot * frac / dLen)   # directed fluid -> boundary
            # solid receives +jVec (pushed away), fluid receives -jVec
            f.vel[i] = f.vel[i] - jVec * invMi
            if kind == MpKindRigid:
              let dIdx = int(c.rDenseIdx[own])
              w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + jVec * w.arena.sims[dIdx].invMass
              w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel +
                w.arena.sims[dIdx].invInertiaWorld * cross(xb - w.arena.sims[dIdx].pos, jVec)
              w.wakeBody(c.rigidBinds[own].handle)
            elif kind == MpKindSoft:
              let tv = c.softBinds[own].triVerts[sub]
              let bw = c.softBinds[own].baryWeights[sub]
              for k in 0 ..< 3:
                let vIdx = tv[k]
                let wv = softs[own].invMass[vIdx]
                if wv > T(0) and bw[k] > T(0):
                  softs[own].vel[vIdx] = softs[own].vel[vIdx] + jVec * (bw[k] * wv)
            else:
              let xW = arts[own].xWorld[sub]
              arts[own].applyImpulseFullTree(sub, worldPointWrenchInLink(xW, xb, jVec))
    if slabOk:
      let dCnt = int(c.dbSlab.counts[i])
      let dBase = i * int(c.dbSlab.maxSlab)
      let dLim = min(dCnt, int(c.dbSlab.maxSlab))
      for dk in 0 ..< dLim: pass2(c.dbSlab.slab[dBase + dk])
      if c.dbSlab.hasOverflow and dCnt > int(c.dbSlab.maxSlab):
        for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): pass2(c.dbSlab.ovIdx[e])
    else:
      for e in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]): pass2(f.scratch.dbIdx[e])
    f.cavAcImpulse[i] = T(0)


proc addElasticWallPanel*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  panel: ElasticWallPanel[T];
  center: Vec3[T];
): int {.discardable.} =
  ## Slice 38: registers a fluid-loaded elastic wall panel at `center` (used as the
  ## acoustic centre for external baffled far-field radiation).
  result = c.elasticWalls.len
  c.elasticWalls.add(panel)
  c.elasticWallCenters.add(center)

proc stepCouplerElasticWalls*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: PbfFluidSystem[T];
  subDt: T;
  projectCavitation: bool;
) =
  ## Slice 38: two-way vibro-acoustic wall step, executed unconditionally every substep
  ## whenever `c.elasticWalls.len > 0` (Trap 4), so free ring-down, diffuse tank
  ## feedback and external radiation continue without active cavitation.
  ## - Loading: cavitation monopole impulses (when `projectCavitation`) are converted to
  ##   an equivalent uniform panel pressure p = sum_i I_i / (dt * A_panel), plus the
  ##   diffuse reverberant pressure sqrt(eSel * rho * c^2) fed back from the tanks.
  ## - Internal radiation `stepRadInt` -> rho*c^2*E/V energy density injected into
  ##   every `probeReverbTanks` band-0 tank.
  ## - External radiation -> baffled far-field `depositPanelRadiationEvent` on probes
  ##   outside the enclosure shoebox (all probes when no enclosure is configured).
  let nW = c.elasticWalls.len
  if nW == 0 or subDt <= T(0):
    return
  let dt = float64(subDt)
  let nf = f.pos.len
  var pCav = 0.0
  if projectCavitation and nf > 0 and f.hasActiveCavitation() and f.cavAcImpulseSigned.len == nf:
    var impSum = 0.0
    for i in 0 ..< nf:
      impSum += abs(float64(f.cavAcImpulseSigned[i]))
    pCav = impSum / dt
  let rhoInt = max(float64(f.cfg.restDensity), 1e-9)
  let cInt = if float64(f.cfg.cavitation.soundSpeedL) > 0.0: float64(f.cfg.cavitation.soundSpeedL) else: 1482.0
  var fModal: array[MaxWallModes, T]
  let encOn = c.acousticEnclosure.enabled
  let bMin = c.acousticEnclosure.shoebox.bMin
  let bMax = c.acousticEnclosure.shoebox.bMax
  var vCav = 1.0
  if encOn:
    vCav = max(float64(bMax.x - bMin.x), 1e-9) * max(float64(bMax.y - bMin.y), 1e-9) * max(float64(bMax.z - bMin.z), 1e-9)
  for wIdx in 0 ..< nW:
    var pDiff = 0.0
    if c.probeReverbTanks.len > 0:
      var p2Diff = 0.0
      for t in 0 ..< c.probeReverbTanks.len:
        if c.probeReverbTanks[t].nBands > 0:
          # tank.energy[0] is remaining SEL [Pa^2 * s]; instantaneous mean-square
          # diffuse pressure is energy * (1 - decayFactor) / dtBin [Pa^2].
          let eSel = max(c.probeReverbTanks[t].energy[0], 0.0)
          let frac = max(1.0 - c.probeReverbTanks[t].decayFactor[0], 0.0)
          let dtB = max(c.probeReverbTanks[t].dtBin, 1e-12)
          p2Diff += eSel * frac / dtB
      p2Diff /= float64(c.probeReverbTanks.len)
      pDiff = sqrt(max(p2Diff, 0.0))
    let area = max(float64(c.elasticWalls[wIdx].area), 1e-12)
    projectUniformPressure(c.elasticWalls[wIdx], pCav / area + pDiff, fModal)
    var sRadI, sRadE = 0.0
    stepPanelNewmarkTrapezoidal(c.elasticWalls[wIdx], fModal, dt, sRadI, sRadE)
    if c.probeReverbTanks.len > 0 and sRadI > 0.0:
      # Acoustic energy density dW = sRadI / vCav [J/m^3] -> d(p^2) = rho*c^2 * dW [Pa^2]
      # -> step SEL contribution dSel = d(p^2) * dt [Pa^2 * s].
      let dSelInt = (rhoInt * cInt * cInt) * (sRadI / vCav) * dt
      for t in 0 ..< c.probeReverbTanks.len:
        injectDiffuseEnergy(c.probeReverbTanks[t], 0, dSelInt)
    if c.acousticProbes.len > 0:
      let qDdot = evalPanelFarFieldAccel(c.elasticWalls[wIdx], fModal)
      let center =
        if wIdx < c.elasticWallCenters.len: c.elasticWallCenters[wIdx]
        else: zeroVec3[T]()
      let rhoExt = max(float64(c.elasticWalls[wIdx].spec.rhoFluidExt), 0.0)
      let cExt = max(float64(c.elasticWalls[wIdx].spec.cFluidExt), 1.0)
      for pIdx in 0 ..< c.acousticProbes.len:
        let pp = c.acousticProbes[pIdx].pos
        let inside = encOn and
          float64(pp.x) >= float64(bMin.x) and float64(pp.x) <= float64(bMax.x) and
          float64(pp.y) >= float64(bMin.y) and float64(pp.y) <= float64(bMax.y) and
          float64(pp.z) >= float64(bMin.z) and float64(pp.z) <= float64(bMax.z)
        if inside: continue
        depositPanelRadiationEvent(
          c.acousticProbes[pIdx], center, c.simTime, dt, cExt, rhoExt, qDdot, sRadE
        )

proc couplerVibroAcousticHash*[T: SomeFloat](c: MultiPhysicsCoupler[T]): uint64 =
  ## Slice 38 (Trap 6): hashes elastic wall panels, acoustic probes and diffuse reverb
  ## tanks without changing the `multiPhysicsStateHash` signature.
  var h = initStateHasher()
  h.updateUint64(uint64(c.elasticWalls.len))
  for wIdx in 0 ..< c.elasticWalls.len:
    h.updateUint64(vibroPanelStateHash(c.elasticWalls[wIdx]))
    if wIdx < c.elasticWallCenters.len:
      h.update(c.elasticWallCenters[wIdx])
  h.updateUint64(uint64(c.acousticProbes.len))
  for pIdx in 0 ..< c.acousticProbes.len:
    let pr = c.acousticProbes[pIdx]
    h.updateUint64(cast[uint64](pr.totalDeposited))
    h.updateUint64(cast[uint64](pr.overflowCount))
    for s in 0 ..< pr.pWave.len:
      h.update(pr.pWave[s])
    for s in 0 ..< pr.eSel.len:
      h.update(pr.eSel[s])
  h.updateUint64(uint64(c.probeReverbTanks.len))
  for t in 0 ..< c.probeReverbTanks.len:
    let tk = c.probeReverbTanks[t]
    h.updateUint64(uint64(tk.lastDrainedBin + 1))
    for b in 0 ..< tk.energy.len:
      h.update(tk.energy[b])
  h.finish()

proc stepMultiPhysicsImpl[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: var PbfFluidSystem[T];
  w: var PhysicsWorld[T];
  softs: var openArray[SoftBody[T]];
  arts: var openArray[Articulation[T]];
  gravity: Vec3[T];
  dt: T;
  pool: ptr ForkJoinPool;
) =
  if not w.numericalCouplerPreflight(gravity, dt):
    return
  if dt <= T(0):
    c.lastSubsteps = 0
    f.lastSubsteps = 0
    return
  let nf = f.pos.len
  let nr = c.rigidBinds.len
  let ns = min(softs.len, c.softBinds.len)
  let na = min(arts.len, c.artBinds.len)

  # All-Paradigm Frame-Level CFL (Design A+) when f.cfg.enableCfl is true
  var nSub = max(1, f.cfg.substeps)
  if f.cfg.enableCfl:
    var vMaxSolid = T(0)
    for r in 0 ..< nr:
      let dIdx = w.arena.denseIndex(c.rigidBinds[r].handle)
      if dIdx >= 0:
        let st = w.arena.states[dIdx]
        let rad = if r < c.rMaxLocalRad.len: c.rMaxLocalRad[r] else: T(0)
        let vR = length(st.linVel) + length(st.angVel) * rad
        if vR > vMaxSolid: vMaxSolid = vR
    for s in 0 ..< ns:
      for v in softs[s].vel:
        let vv = length(v)
        if vv > vMaxSolid: vMaxSolid = vv
    for a in 0 ..< na:
      for l in 0 ..< arts[a].v.len:
        let rad = if a < c.artLinkMaxRad.len and l < c.artLinkMaxRad[a].len: c.artLinkMaxRad[a][l] else: T(0)
        let vA = length(arts[a].v[l].lin) + length(arts[a].v[l].ang) * rad
        if vA > vMaxSolid: vMaxSolid = vA
    var maxV2 = T(0)
    for i in 0 ..< nf:
      let v2 = lengthSq(f.vel[i])
      if v2 > maxV2: maxV2 = v2
    let vFluid = sqrt(maxV2)
    let gMag = length(gravity)
    let dx = f.cfg.particleSpacing
    let cfl = if f.cfg.cflFactor > T(0): f.cfg.cflFactor else: T(0.45)
    let minSub = max(1, f.cfg.cflMinSubsteps)
    let maxSub = max(minSub, f.cfg.cflMaxSubsteps)
    let mp = f.cfg.multiPhysicsCfl
    let anyMp = mp.enableCapillary or mp.enableMarangoni or mp.enableBuoyancy
    if not anyMp:
      let vMax = max(max(vFluid, vMaxSolid) + gMag * dt, sqrt(dx * gMag))
      let denom = cfl * dx
      if vMax > T(1e-12) and denom > T(1e-12):
        nSub = clamp(int(ceil((dt * vMax) / denom)), minSub, maxSub)
      else:
        nSub = minSub
    else:
      let b = collectMultiPhysicsCflBounds(f)
      nSub = computeMultiPhysicsCflSubsteps(
        dt, dx, f.kernel.h, max(vFluid, vMaxSolid), gMag,
        b.betaMax, b.dTMax, b.rhoMin, b.sigmaMax, b.sigmaTMax,
        cfl, mp.cCap, minSub, maxSub, mp
      )
  c.lastSubsteps = nSub
  f.lastSubsteps = nSub

  let subDt = dt / T(nSub)
  let invSubDt = T(1) / subDt
  let useSlab = c.cfg.useSlabSimd and f.cfg.kernelKind == fkWendlandC2 and f.cfg.solverMode == psmJacobi and nf > 0
  let ms = max(1'i32, c.cfg.slabMaxPerParticle)

  # Ensure scratch buffers (allocates only once on first step / size change)
  if c.rDenseIdx.len != nr:
    c.rDenseIdx.setLen(nr); c.rViews.setLen(nr); c.rVel.setLen(nr); c.rOmega.setLen(nr)
    c.rLinImp.setLen(nr); c.rAngImp.setLen(nr); c.rTouched.setLen(nr)
  if c.sViews.len != ns: c.sViews.setLen(ns)
  if c.softAabbs.len != ns: c.softAabbs.setLen(ns)
  if c.porousSoftBestB.len != ns:
    c.porousSoftBestB.setLen(ns); c.porousSoftBestR2.setLen(ns)
    c.porousSoftVertCount.setLen(ns); c.porousSoftVertImp.setLen(ns)
  for s in 0 ..< ns:
    let nv = softs[s].vel.len
    if c.porousSoftVertCount[s].len != nv: c.porousSoftVertCount[s].setLen(nv)
    if c.porousSoftVertImp[s].len != nv: c.porousSoftVertImp[s].setLen(nv)
  if c.aViews.len != na or c.artKDiag.len != na:
    c.aViews.setLen(na); c.artKDiag.setLen(na); c.artKFull.setLen(na)
    c.artDvBuf.setLen(na); c.artDdqBuf.setLen(na); c.artLinkImp.setLen(na)
    c.artRk4Scratch.setLen(na); c.artKFresh.setLen(na)
  if c.porousArtBestB.len != na:
    c.porousArtBestB.setLen(na); c.porousArtBestR2.setLen(na)
    c.porousArtCount.setLen(na); c.porousArtLinkImp.setLen(na)
  for a in 0 ..< na:
    let nL = arts[a].links.len
    if c.artKDiag[a].len != nL: c.artKDiag[a].setLen(nL)
    if c.artKFull[a].len != nL * nL: c.artKFull[a].setLen(nL * nL)
    if c.artDvBuf[a].len != nL: c.artDvBuf[a].setLen(nL)
    if c.artDdqBuf[a].len != arts[a].nV: c.artDdqBuf[a].setLen(arts[a].nV)
    if c.artLinkImp[a].len != nL: c.artLinkImp[a].setLen(nL)
    if c.porousArtLinkImp[a].len != nL: c.porousArtLinkImp[a].setLen(nL)
    c.artRk4Scratch[a].ensureRk4Scratch(arts[a].nQ, arts[a].nV)
  if f.scratch.pred.len < nf:
    f.reserveFluidScratch(nf, f.staticBoundaryPos.len, 64)
  f.ensureFluidScratch()
  # Trap 1: always call refreshStaticGridIfDirty so sbPosX/Y/Z & staticGrid.posX/Y/Z are populated
  f.refreshStaticGridIfDirty()
  if f.fluidGrid.tableSize < nf * 2:
    f.fluidGrid = initFluidHashGrid[T](f.kernel.h, max(16, nf))
  if c.surfNormals.len != nf: c.surfNormals.setLen(nf)
  if c.hydroDv.len != nf: c.hydroDv.setLen(nf)

  var totalDb = 0
  for r in 0 ..< nr: totalDb += c.rigidBinds[r].localPts.len
  for s in 0 ..< ns: totalDb += c.softBinds[s].triVerts.len
  for a in 0 ..< na:
    for l in 0 ..< c.artBinds[a].links.len: totalDb += c.artBinds[a].links[l].localPts.len
  if c.dbPos.len != totalDb:
    c.dbPos.setLen(totalDb); c.dbPosX.setLen(totalDb); c.dbPosY.setLen(totalDb); c.dbPosZ.setLen(totalDb)
    c.dbVel.setLen(totalDb); c.dbPsi.setLen(totalDb)
    c.dbKind.setLen(totalDb); c.dbOwnerIdx.setLen(totalDb); c.dbSubIdx.setLen(totalDb)
  if c.hasDynHetThermal and c.dbCond.len != totalDb:
    c.dbCond.setLen(totalDb); c.dbRobinH.setLen(totalDb); c.dbFlux.setLen(totalDb)
    c.dbNormal.setLen(totalDb); c.dbHet.setLen(totalDb); c.dbSampleIdx.setLen(totalDb)
  if not c.dynGridInit or c.dynGrid.tableSize < totalDb * 2:
    c.dynGrid = initFluidHashGrid[T](f.kernel.h, max(64, totalDb))
    if f.scratch.dbIdx.len < nf * 64: f.scratch.dbIdx = newSeqOfCap[int32](nf * 64)
    c.dynGridInit = true
  if useSlab:
    f.scratch.ffSlab.reserveSlab(nf, ms)
    f.scratch.sbSlab.reserveSlab(nf, ms)
    c.dbSlab.reserveSlab(nf, ms)

  let wSavedGrav = w.cfg.gravity
  try:
    w.cfg.gravity = gravity

    for sub in 0 ..< nSub:
      # 1. Advance Rigid, Soft, and Articulation by subDt (Arch B lockstep)
      let useThermFric = c.hasAnyThermalFriction()
      if useThermFric:
        let nDense = w.arena.len
        if c.denseToRigidBind.len < nDense: c.denseToRigidBind.setLen(nDense)
        for d in 0 ..< nDense: c.denseToRigidBind[d] = -1'i32
        for r in 0 ..< nr:
          let d = w.arena.denseIndex(c.rigidBinds[r].handle)
          if d >= 0 and d < nDense: c.denseToRigidBind[d] = int32(r)
      let savedPairFric = w.pairFrictionOverride
      let savedPairPtr = w.pairFrictionUserPtr
      if useThermFric:
        w.pairFrictionOverride = mpRigidPairFrictionCb[T]
        w.pairFrictionUserPtr = addr c
      try:
        w.step(subDt)
      finally:
        w.pairFrictionOverride = savedPairFric
        w.pairFrictionUserPtr = savedPairPtr
      if w.isNumericallyFaulted():
        break
      c.lastSubDt = subDt
      let hasFricHeat = c.cfg.enableSolidThermalCoupling and c.cfg.frictionHeating.kind != fhpNone
      let hasWear = c.hasAnyArchardWear()
      let drainSr = (c.cfg.enableSolidThermalCoupling and (c.cfg.enableSolidContactConduction or hasFricHeat)) or hasWear
      if drainSr: c.srContacts.setLen(0)
      for s in 0 ..< ns:
        var invPhi = T(1)
        var invTh = T(1)
        if s < c.softThermal.len and c.softThermal[s].enabled:
          if c.softThermal[s].softeningModel.kind != tsmNone:
            let phiS = evalStiffnessScale(c.softThermal[s].softeningModel, c.softThermal[s].temp)
            invPhi = T(1) / max(phiS, T(1e-6))
          if c.softThermal[s].expansionModel.kind != texNone and c.softThermal[s].expansionModel.alphaL != T(0):
            invTh = T(1) / evalThermalStretch(c.softThermal[s].expansionModel, c.softThermal[s].temp)
        if c.cfg.enableRigidSoftContact:
          if useThermFric:
            var srCtx = SoftRigidFricCtx[T](coupler: addr c, softIdx: int32(s))
            stepSoftWithWorldZeroAlloc(
              softs[s], w, subDt, c.softRigidScratch, gravity,
              invStiffScale = invPhi,
              pairFrictionOverride = mpSoftRigidPairFrictionCb[T],
              pairFrictionUserPtr = addr srCtx,
              invThermalStretch = invTh,
            )
          else:
            stepSoftWithWorldZeroAlloc(
              softs[s], w, subDt, c.softRigidScratch, gravity,
              invStiffScale = invPhi,
              invThermalStretch = invTh,
            )
          if drainSr and c.softRigidScratch.normalImpulse.len >= softs[s].invMass.len:
            # Drain this soft body's per-vertex impulses & frictional heat before shared scratch is overwritten
            let hasFricBuf = c.softRigidScratch.frictionEnergyJ.len >= softs[s].invMass.len
            let hasMuBuf = c.softRigidScratch.penMu.len >= softs[s].invMass.len
            for vi in 0 ..< softs[s].invMass.len:
              let imp = c.softRigidScratch.normalImpulse[vi]
              let fE = if hasFricBuf: c.softRigidScratch.frictionEnergyJ[vi] else: T(0)
              let ri = int(c.softRigidScratch.normalImpulseRigid[vi])
              if (imp > T(0) or fE != T(0)) and ri >= 0 and ri < c.softRigidScratch.rigids.len:
                let rSnap = c.softRigidScratch.rigids[ri]
                let spdA = if hasFricBuf: c.softRigidScratch.frictionSweepSpeed[vi] else: T(0)
                let pw = softs[s].origin + softs[s].localPos[vi]
                let vRigAtP = rSnap.linVel + cross(rSnap.angVel, pw - rSnap.pos)
                let spdB = length(vRigAtP)
                let muV = if hasMuBuf: c.softRigidScratch.penMu[vi] else: T(0)
                c.srContacts.add(SoftRigidThermalContact[T](
                  softIdx: int32(s), rigidDense: int32(rSnap.denseIdx),
                  impulse: imp, frictionEnergyJ: fE,
                  sweepSpeedA: spdA, sweepSpeedB: spdB, muEff: muV))
        else:
          stepSoftBody(softs[s], subDt, gravity, invStiffScale = invPhi, invThermalStretch = invTh)
      for a in 0 ..< na:
        if c.cfg.useArtRk4:
          stepArticulationRk4ZeroAlloc(arts[a], gravity, subDt, c.artRk4Scratch[a])
        else:
          stepArticulationSE(arts[a], gravity, subDt)

      # 2. Direct Solid-Articulation 2-way contacts (Rigid-Art warm-start + Soft-Art, sharing fresh K_L)
      for a in 0 ..< na: c.artKFresh[a] = false
      if c.cfg.enableRigidArtContact and nr > 0 and na > 0:
        resolveRigidArtContacts(c, w, arts, subDt, reuseArtK = true)
      if c.cfg.enableSoftArtContact and ns > 0 and na > 0:
        resolveSoftArtContacts(c, softs, arts, subDt, reuseArtK = true)

      # 3. Refresh solid views & K_L / K_{b,a}, pack unified tagged dynamic-boundary SoA
      var dbCount = 0
      for r in 0 ..< nr:
        let dIdx = w.arena.denseIndex(c.rigidBinds[r].handle)
        c.rDenseIdx[r] = int32(dIdx)
        if dIdx < 0:
          c.rViews[r] = MpRigidView[T](isDyn: false)
          continue
        template sim(): untyped = w.arena.sims[dIdx]
        let st = w.arena.states[dIdx]
        c.rViews[r] = MpRigidView[T](
          isDyn: sim.kind == btDynamic and sim.invMass > T(0),
          pos: sim.pos, invMass: sim.invMass, invInertiaWorld: sim.invInertiaWorld,
        )
        c.rVel[r] = st.linVel; c.rOmega[r] = st.angVel
        for k in 0 ..< c.rigidBinds[r].localPts.len:
          let rOff = rotate(sim.rot, c.rigidBinds[r].localPts[k])
          let xb = sim.pos + rOff
          c.dbPos[dbCount] = xb
          c.dbPosX[dbCount] = xb.x; c.dbPosY[dbCount] = xb.y; c.dbPosZ[dbCount] = xb.z
          c.dbVel[dbCount] = st.linVel + cross(st.angVel, rOff)
          c.dbPsi[dbCount] = c.rigidBinds[r].psi[k]
          c.dbKind[dbCount] = MpKindRigid
          c.dbOwnerIdx[dbCount] = int32(r)
          c.dbSubIdx[dbCount] = int32(k)
          if c.hasDynHetThermal:
            c.dbHet[dbCount] = false
            if r < c.rigidDynTherm.len and k < c.rigidDynTherm[r].len and c.rigidDynTherm[r][k].active:
              let smp = c.rigidDynTherm[r][k]
              c.dbHet[dbCount] = true
              c.dbCond[dbCount] = smp.conductivity
              c.dbRobinH[dbCount] = smp.robinH
              c.dbFlux[dbCount] = smp.imposedFlux
              c.dbNormal[dbCount] = if smp.hasNormal: rotate(sim.rot, smp.localNormal) else: zeroVec3[T]()
          inc dbCount

      for s in 0 ..< ns:
        c.sViews[s] = MpSoftView[T](
          invMass: if softs[s].invMass.len > 0: cast[ptr UncheckedArray[T]](addr softs[s].invMass[0]) else: nil,
          triVerts: if c.softBinds[s].triVerts.len > 0: cast[ptr UncheckedArray[array[3, int32]]](addr c.softBinds[s].triVerts[0]) else: nil,
          baryWeights: if c.softBinds[s].baryWeights.len > 0: cast[ptr UncheckedArray[array[3, T]]](addr c.softBinds[s].baryWeights[0]) else: nil,
        )
        let insetDist = c.softBinds[s].insetDistance
        for k in 0 ..< c.softBinds[s].triVerts.len:
          let tv = c.softBinds[s].triVerts[k]
          let bw = c.softBinds[s].baryWeights[k]
          let p0 = softs[s].origin + softs[s].localPos[tv[0]]
          let p1 = softs[s].origin + softs[s].localPos[tv[1]]
          let p2 = softs[s].origin + softs[s].localPos[tv[2]]
          var xb = p0 * bw[0] + p1 * bw[1] + p2 * bw[2]
          if insetDist > T(0):
            let n = cross(p1 - p0, p2 - p0)
            let nl = length(n)
            if nl > T(1e-12): xb = xb - n * (insetDist / nl)
          let vb = softs[s].vel[tv[0]] * bw[0] + softs[s].vel[tv[1]] * bw[1] + softs[s].vel[tv[2]] * bw[2]
          c.dbPos[dbCount] = xb
          c.dbPosX[dbCount] = xb.x; c.dbPosY[dbCount] = xb.y; c.dbPosZ[dbCount] = xb.z
          c.dbVel[dbCount] = vb; c.dbPsi[dbCount] = c.softBinds[s].restPsi[k]
          c.dbKind[dbCount] = MpKindSoft; c.dbOwnerIdx[dbCount] = int32(s); c.dbSubIdx[dbCount] = int32(k)
          if c.hasDynHetThermal:
            c.dbHet[dbCount] = false
            if s < c.softDynTherm.len and k < c.softDynTherm[s].len and c.softDynTherm[s][k].active:
              let smp = c.softDynTherm[s][k]
              c.dbHet[dbCount] = true
              c.dbCond[dbCount] = smp.conductivity
              c.dbRobinH[dbCount] = smp.robinH
              c.dbFlux[dbCount] = smp.imposedFlux
              let nTri = cross(p1 - p0, p2 - p0)
              let nlT = length(nTri)
              c.dbNormal[dbCount] = if nlT > T(1e-12): nTri * (T(1) / nlT) else: zeroVec3[T]()
          inc dbCount

      for a in 0 ..< na:
        arts[a].forwardKinematics()
        let nL = arts[a].links.len
        arts[a].precomputeSpatialInvInertia(c.artKDiag[a], c.artKFull[a], c.artDvBuf[a], computeCrossLinks = (c.artBinds[a].useCrossLinks and nL <= 16))
        c.aViews[a] = MpArtView[T](
          nLinks: nL, useCrossLinks: c.artBinds[a].useCrossLinks and nL <= 16,
          xWorld: if nL > 0: cast[ptr UncheckedArray[SpatialTransform[T]]](addr arts[a].xWorld[0]) else: nil,
          kDiag: if nL > 0: cast[ptr UncheckedArray[Mat6[T]]](addr c.artKDiag[a][0]) else: nil,
          kFull: if nL > 0: cast[ptr UncheckedArray[Mat6[T]]](addr c.artKFull[a][0]) else: nil,
        )
        for lIdx in 0 ..< c.artBinds[a].links.len:
          let xW = arts[a].xWorld[lIdx]
          let eT = transpose(xW.E)
          for k in 0 ..< c.artBinds[a].links[lIdx].localPts.len:
            let xb = xW.r + eT * c.artBinds[a].links[lIdx].localPts[k]
            let vb = linkPointVelocityWorld(xW, arts[a].v[lIdx], xb)
            c.dbPos[dbCount] = xb
            c.dbPosX[dbCount] = xb.x; c.dbPosY[dbCount] = xb.y; c.dbPosZ[dbCount] = xb.z
            c.dbVel[dbCount] = vb; c.dbPsi[dbCount] = c.artBinds[a].links[lIdx].psi[k]
            c.dbKind[dbCount] = MpKindArt; c.dbOwnerIdx[dbCount] = int32(a); c.dbSubIdx[dbCount] = int32(lIdx)
            if c.hasDynHetThermal:
              c.dbHet[dbCount] = false
              if a < c.artDynTherm.len and lIdx < c.artDynTherm[a].len and k < c.artDynTherm[a][lIdx].len and
                 c.artDynTherm[a][lIdx][k].active:
                let smp = c.artDynTherm[a][lIdx][k]
                c.dbHet[dbCount] = true
                c.dbCond[dbCount] = smp.conductivity
                c.dbRobinH[dbCount] = smp.robinH
                c.dbFlux[dbCount] = smp.imposedFlux
                c.dbNormal[dbCount] = if smp.hasNormal: eT * smp.localNormal else: zeroVec3[T]()
            inc dbCount

      # Zero solid reaction accumulators
      for r in 0 ..< nr:
        c.rLinImp[r] = zeroVec3[T](); c.rAngImp[r] = zeroVec3[T](); c.rTouched[r] = false
      for a in 0 ..< na:
        for l in 0 ..< arts[a].links.len: c.artLinkImp[a][l] = zeroSpatialVec[T]()

      let alphaTilde = f.cfg.compliance / (subDt * subDt)
      let invRho0 = T(1) / f.cfg.restDensity
      let invM = T(1) / f.particleMass
      let sp = f.cfg.particleSpacing
      let vol0 = sp * sp * sp
      let omega = f.cfg.jacobiOmega
      let hasStatic = f.staticBoundaryPos.len > 0
      let useBouss = f.hasActiveBoussinesq()
      let useThermExp = f.hasActiveThermalExpansion()
      let useMar = f.hasActiveMarangoni()
      let useInt = f.hasActiveInterfacialTension()
      let useSurfBc = f.hasActiveThermalSurfaceBc()
      let useWet = f.hasActiveWetting()
      if nf > 0 and (useBouss or useThermExp or useMar or useInt or f.hasActiveThermal()) and f.temp.len != nf:
        let tDef = if f.isMultiphase and f.phases.len > 0: f.phases[0].thermal.tRef else: f.cfg.thermal.tRef
        f.initThermalState(tDef)
      if nf > 0 and useThermExp:
        f.populateThermVol0()

      if useSlab:
        # 4a. Predict fluid SoA positions & ContigSlab neighbor search (+ opt-in Boussinesq)
        for i in 0 ..< nf:
          var acc = gravity
          if useBouss:
            let bDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].buoyancy else: f.cfg.buoyancy
            acc = acc + evalBoussinesqAccel(bDef, f.temp[i], gravity)
          f.vel[i] = f.vel[i] + acc * subDt
          let pr = f.pos[i] + f.vel[i] * subDt
          f.scratch.predX[i] = pr.x; f.scratch.predY[i] = pr.y; f.scratch.predZ[i] = pr.z
          f.scratch.lam[i] = T(0)

        f.fluidGrid.rebuildFluidGridSoa(
          f.scratch.predX.toOpenArray(0, nf - 1),
          f.scratch.predY.toOpenArray(0, nf - 1),
          f.scratch.predZ.toOpenArray(0, nf - 1),
        )
        if dbCount > 0:
          c.dynGrid.rebuildFluidGridSoa(
            c.dbPosX.toOpenArray(0, dbCount - 1),
            c.dbPosY.toOpenArray(0, dbCount - 1),
            c.dbPosZ.toOpenArray(0, dbCount - 1),
          )

        if pool != nil:
          queryFluidNeighborsSlabParallel(f.fluidGrid, f.scratch.predX.toOpenArray(0, nf - 1), f.scratch.predY.toOpenArray(0, nf - 1), f.scratch.predZ.toOpenArray(0, nf - 1), f.kernel.h, true, f.scratch.ffSlab, pool[])
          if hasStatic:
            queryFluidNeighborsSlabParallel(f.staticGrid, f.scratch.predX.toOpenArray(0, nf - 1), f.scratch.predY.toOpenArray(0, nf - 1), f.scratch.predZ.toOpenArray(0, nf - 1), f.kernel.h, false, f.scratch.sbSlab, pool[])
          else:
            f.scratch.sbSlab.active = false; f.scratch.sbSlab.hasOverflow = false
          if dbCount > 0:
            queryFluidNeighborsSlabParallel(c.dynGrid, f.scratch.predX.toOpenArray(0, nf - 1), f.scratch.predY.toOpenArray(0, nf - 1), f.scratch.predZ.toOpenArray(0, nf - 1), f.kernel.h, false, c.dbSlab, pool[])
          else:
            c.dbSlab.active = false; c.dbSlab.hasOverflow = false
        else:
          queryFluidNeighborsSlab(f.fluidGrid, f.scratch.predX.toOpenArray(0, nf - 1), f.scratch.predY.toOpenArray(0, nf - 1), f.scratch.predZ.toOpenArray(0, nf - 1), f.kernel.h, true, f.scratch.ffSlab)
          if hasStatic:
            queryFluidNeighborsSlab(f.staticGrid, f.scratch.predX.toOpenArray(0, nf - 1), f.scratch.predY.toOpenArray(0, nf - 1), f.scratch.predZ.toOpenArray(0, nf - 1), f.kernel.h, false, f.scratch.sbSlab)
          else:
            f.scratch.sbSlab.active = false; f.scratch.sbSlab.hasOverflow = false
          if dbCount > 0:
            queryFluidNeighborsSlab(c.dynGrid, f.scratch.predX.toOpenArray(0, nf - 1), f.scratch.predY.toOpenArray(0, nf - 1), f.scratch.predZ.toOpenArray(0, nf - 1), f.kernel.h, false, c.dbSlab)
          else:
            c.dbSlab.active = false; c.dbSlab.hasOverflow = false

        # 5a. Unified 4-Paradigm ContigSlab + Simd4 XPBD-PBF pressure iterations
        var sCtx = UnifiedSlabCtx[T](
          n: nf, invM: invM, rho0: f.cfg.restDensity, invRho0: invRho0, vol0: vol0,
          wSelf: f.kernel.wZero, omega: omega, alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps,
          invH: f.kernel.invH, h2: f.kernel.h2, cW: f.kernel.cW, cGradW: f.kernel.cGradW,
          isMultiphase: f.isMultiphase,
          useThermExp: useThermExp,
          thermVol0: if useThermExp: cast[ptr UncheckedArray[T]](addr f.scratch.thermVol0[0]) else: nil,
          px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
          py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
          pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
          dpx: cast[ptr UncheckedArray[T]](addr f.scratch.dpX[0]),
          dpy: cast[ptr UncheckedArray[T]](addr f.scratch.dpY[0]),
          dpz: cast[ptr UncheckedArray[T]](addr f.scratch.dpZ[0]),
          lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
          dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
          rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
          pInvMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pInvMass[0]) else: nil,
          phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
          phases: if f.isMultiphase: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
          ffMax: f.scratch.ffSlab.maxSlab, sbMax: f.scratch.sbSlab.maxSlab, dbMax: c.dbSlab.maxSlab,
          ffCnt: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]),
          ffSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]),
          ffOvOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]),
          ffOvIdx: if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
          sbCnt: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
          sbSlab: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
          sbOvOff: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
          sbOvIdx: if hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
          dbCnt: if dbCount > 0: cast[ptr UncheckedArray[int32]](addr c.dbSlab.counts[0]) else: nil,
          dbSlab: if dbCount > 0: cast[ptr UncheckedArray[int32]](addr c.dbSlab.slab[0]) else: nil,
          dbOvOff: if dbCount > 0: cast[ptr UncheckedArray[int32]](addr c.dbSlab.ovOff[0]) else: nil,
          dbOvIdx: if dbCount > 0 and c.dbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr c.dbSlab.ovIdx[0]) else: nil,
          ffHasOv: f.scratch.ffSlab.hasOverflow,
          sbHasOv: hasStatic and f.scratch.sbSlab.hasOverflow,
          dbHasOv: dbCount > 0 and c.dbSlab.hasOverflow,
          hasStatic: hasStatic,
          hasDyn: dbCount > 0,
          sbPx: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
          sbPy: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
          sbPz: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
          sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
          dbPx: if dbCount > 0: cast[ptr UncheckedArray[T]](addr c.dbPosX[0]) else: nil,
          dbPy: if dbCount > 0: cast[ptr UncheckedArray[T]](addr c.dbPosY[0]) else: nil,
          dbPz: if dbCount > 0: cast[ptr UncheckedArray[T]](addr c.dbPosZ[0]) else: nil,
          dbPsi: if dbCount > 0: cast[ptr UncheckedArray[T]](addr c.dbPsi[0]) else: nil,
          dbKind: if dbCount > 0: cast[ptr UncheckedArray[uint8]](addr c.dbKind[0]) else: nil,
          dbOwnerIdx: if dbCount > 0: cast[ptr UncheckedArray[int32]](addr c.dbOwnerIdx[0]) else: nil,
          dbSubIdx: if dbCount > 0: cast[ptr UncheckedArray[int32]](addr c.dbSubIdx[0]) else: nil,
          rViews: if nr > 0: cast[ptr UncheckedArray[MpRigidView[T]]](addr c.rViews[0]) else: nil,
          sViews: if ns > 0: cast[ptr UncheckedArray[MpSoftView[T]]](addr c.sViews[0]) else: nil,
          aViews: if na > 0: cast[ptr UncheckedArray[MpArtView[T]]](addr c.aViews[0]) else: nil,
        )

        for iter in 0 ..< max(0, f.cfg.iterations):
          if pool != nil:
            pool[].parallelFor(nf, 32, unifiedSlabPassAWorker[T], addr sCtx)
            pool[].parallelFor(nf, 32, unifiedSlabPassBWorker[T], addr sCtx)
          else:
            unifiedSlabPassAWorker[T](0, nf, addr sCtx)
            unifiedSlabPassBWorker[T](0, nf, addr sCtx)

          # Canonical ascending-i fluid update & solid pressure impulse reduction (Trap 2: reads dbSlab)
          for i in 0 ..< nf:
            let dli = f.scratch.dLam[i]
            if dli != T(0) and dbCount > 0:
              let xi = vec3(f.scratch.predX[i], f.scratch.predY[i], f.scratch.predZ[i])
              let scale = -omega * dli * invSubDt * invRho0
              template applyReaction(bIdx: int32) =
                let xb = c.dbPos[bIdx]
                let diff = xi - xb
                let r2 = lengthSq(diff)
                if r2 < f.kernel.h2:
                  let imp = evalGradW(f.kernel, diff, sqrt(r2)) * (c.dbPsi[bIdx] * scale)
                  let kind = c.dbKind[bIdx]
                  let own = c.dbOwnerIdx[bIdx]
                  let sub = c.dbSubIdx[bIdx]
                  if kind == MpKindRigid:
                    if c.rViews[own].isDyn:
                      c.rLinImp[own] = c.rLinImp[own] + imp
                      c.rAngImp[own] = c.rAngImp[own] + cross(xb - c.rViews[own].pos, imp)
                      c.rTouched[own] = true
                  elif kind == MpKindSoft:
                    let tv = c.softBinds[own].triVerts[sub]
                    let bw = c.softBinds[own].baryWeights[sub]
                    for k in 0 ..< 3:
                      let vIdx = tv[k]
                      let wv = softs[own].invMass[vIdx]
                      if wv > T(0) and bw[k] > T(0):
                        softs[own].vel[vIdx] = softs[own].vel[vIdx] + imp * (bw[k] * wv)
                  else:
                    let xW = arts[own].xWorld[sub]
                    c.artLinkImp[own][sub] = c.artLinkImp[own][sub] + worldPointWrenchInLink(xW, xb, imp)
              let dCnt = int(c.dbSlab.counts[i])
              let dBase = i * int(c.dbSlab.maxSlab)
              for dk in 0 ..< dCnt: applyReaction(c.dbSlab.slab[dBase + dk])
              if c.dbSlab.hasOverflow:
                for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): applyReaction(c.dbSlab.ovIdx[e])
            f.scratch.predX[i] = f.scratch.predX[i] + f.scratch.dpX[i]
            f.scratch.predY[i] = f.scratch.predY[i] + f.scratch.dpY[i]
            f.scratch.predZ[i] = f.scratch.predZ[i] + f.scratch.dpZ[i]

        if f.cfg.granular.enabled:
          applyMacklinGranularFriction(f, true, pool)
          if c.cfg.enableDynamicBoundaryGranular and dbCount > 0:
            applyDynamicBoundaryGranularFriction(c, f, softs, arts, subDt, dbCount, true)

        # 6a. Commit fluid positions & velocities from SoA
        for i in 0 ..< nf:
          let np = vec3(f.scratch.predX[i], f.scratch.predY[i], f.scratch.predZ[i])
          f.vel[i] = (np - f.pos[i]) * invSubDt
          f.pos[i] = np
      else:
        # 4b. Legacy CSR path: predict fluid positions & unified CSR neighbor search (+ opt-in Boussinesq)
        for i in 0 ..< nf:
          var acc = gravity
          if useBouss:
            let bDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].buoyancy else: f.cfg.buoyancy
            acc = acc + evalBoussinesqAccel(bDef, f.temp[i], gravity)
          f.vel[i] = f.vel[i] + acc * subDt
          f.scratch.pred[i] = f.pos[i] + f.vel[i] * subDt
          f.scratch.lam[i] = T(0)

        f.fluidGrid.rebuildFluidGrid(f.scratch.pred.toOpenArray(0, nf - 1))
        if dbCount > 0:
          c.dynGrid.rebuildFluidGrid(c.dbPos.toOpenArray(0, dbCount - 1))

        if pool != nil:
          queryFluidNeighborsParallel(f.fluidGrid, f.scratch.pred.toOpenArray(0, nf - 1), f.scratch.pred.toOpenArray(0, nf - 1), f.kernel.h, true, f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx, pool[])
          if hasStatic:
            queryFluidNeighborsParallel(f.staticGrid, f.scratch.pred.toOpenArray(0, nf - 1), f.staticBoundaryPos, f.kernel.h, false, f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx, pool[])
          else:
            for i in 0 .. nf: f.scratch.sbOff[i] = 0
          if dbCount > 0:
            queryFluidNeighborsParallel(c.dynGrid, f.scratch.pred.toOpenArray(0, nf - 1), c.dbPos.toOpenArray(0, dbCount - 1), f.kernel.h, false, f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx, pool[])
          else:
            for i in 0 .. nf: f.scratch.dbOff[i] = 0
        else:
          queryFluidNeighbors(f.fluidGrid, f.scratch.pred.toOpenArray(0, nf - 1), f.scratch.pred.toOpenArray(0, nf - 1), f.kernel.h, true, f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx)
          if hasStatic:
            queryFluidNeighbors(f.staticGrid, f.scratch.pred.toOpenArray(0, nf - 1), f.staticBoundaryPos, f.kernel.h, false, f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx)
          else:
            for i in 0 .. nf: f.scratch.sbOff[i] = 0
          if dbCount > 0:
            queryFluidNeighbors(c.dynGrid, f.scratch.pred.toOpenArray(0, nf - 1), c.dbPos.toOpenArray(0, dbCount - 1), f.kernel.h, false, f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx)
          else:
            for i in 0 .. nf: f.scratch.dbOff[i] = 0

        # 5b. Unified 4-Paradigm CSR XPBD-PBF pressure iterations
        var ctxA = UnifiedPassACtx[T](
          n: nf, m: f.particleMass, invM: invM, rho0: f.cfg.restDensity, invRho0: invRho0, vol0: vol0,
          wSelf: f.kernel.wZero, alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps,
          isMultiphase: f.isMultiphase,
          useThermExp: useThermExp,
          thermVol0: if useThermExp and nf > 0: cast[ptr UncheckedArray[T]](addr f.scratch.thermVol0[0]) else: nil,
          kernel: f.kernel,
          pred: if nf > 0: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.pred[0]) else: nil,
          lam: if nf > 0: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]) else: nil,
          dLam: if nf > 0: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]) else: nil,
          rho: if nf > 0: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]) else: nil,
          pInvMass: if f.isMultiphase and nf > 0: cast[ptr UncheckedArray[T]](addr f.pInvMass[0]) else: nil,
          phaseId: if f.isMultiphase and nf > 0: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
          phases: if f.isMultiphase and f.phases.len > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
          ffOff: if f.scratch.ffOff.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
          ffIdx: if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
          sbOff: if f.scratch.sbOff.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]) else: nil,
          sbIdx: if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
          dbOff: if f.scratch.dbOff.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.dbOff[0]) else: nil,
          dbIdx: if f.scratch.dbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.dbIdx[0]) else: nil,
          sbPos: if hasStatic: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
          sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
          dbPos: if dbCount > 0: cast[ptr UncheckedArray[Vec3[T]]](addr c.dbPos[0]) else: nil,
          dbPsi: if dbCount > 0: cast[ptr UncheckedArray[T]](addr c.dbPsi[0]) else: nil,
          dbKind: if dbCount > 0: cast[ptr UncheckedArray[uint8]](addr c.dbKind[0]) else: nil,
          dbOwnerIdx: if dbCount > 0: cast[ptr UncheckedArray[int32]](addr c.dbOwnerIdx[0]) else: nil,
          dbSubIdx: if dbCount > 0: cast[ptr UncheckedArray[int32]](addr c.dbSubIdx[0]) else: nil,
          rViews: if nr > 0: cast[ptr UncheckedArray[MpRigidView[T]]](addr c.rViews[0]) else: nil,
          sViews: if ns > 0: cast[ptr UncheckedArray[MpSoftView[T]]](addr c.sViews[0]) else: nil,
          aViews: if na > 0: cast[ptr UncheckedArray[MpArtView[T]]](addr c.aViews[0]) else: nil,
        )
        var ctxB = UnifiedPassBCtx[T](
          n: nf, m: f.particleMass, invM: invM, invRho0: invRho0, vol0: vol0, omega: omega,
          isMultiphase: f.isMultiphase,
          useThermExp: useThermExp,
          thermVol0: ctxA.thermVol0,
          kernel: f.kernel,
          pred: ctxA.pred, dx: if nf > 0: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.dp[0]) else: nil,
          dLam: ctxA.dLam, pInvMass: ctxA.pInvMass,
          ffOff: ctxA.ffOff, ffIdx: ctxA.ffIdx, sbOff: ctxA.sbOff, sbIdx: ctxA.sbIdx,
          dbOff: ctxA.dbOff, dbIdx: ctxA.dbIdx, sbPos: ctxA.sbPos, sbPsi: ctxA.sbPsi,
          dbPos: ctxA.dbPos, dbPsi: ctxA.dbPsi,
        )

        for iter in 0 ..< max(0, f.cfg.iterations):
          if pool != nil:
            pool[].parallelFor(nf, 32, unifiedPassAWorker[T], addr ctxA)
            pool[].parallelFor(nf, 32, unifiedPassBWorker[T], addr ctxB)
          else:
            unifiedPassAWorker[T](0, nf, addr ctxA)
            unifiedPassBWorker[T](0, nf, addr ctxB)

          # Canonical ascending-i fluid update & solid pressure impulse reduction
          for i in 0 ..< nf:
            let dli = f.scratch.dLam[i]
            if dli != T(0) and dbCount > 0:
              let xi = f.scratch.pred[i]
              let ds = f.scratch.dbOff[i]; let de = f.scratch.dbOff[i + 1]
              let scale = -omega * dli * invSubDt * invRho0
              for e in ds ..< de:
                let b = f.scratch.dbIdx[e]
                let xb = c.dbPos[b]
                let diff = xi - xb
                let r2 = lengthSq(diff)
                if r2 < f.kernel.h2:
                  let imp = evalGradW(f.kernel, diff, sqrt(r2)) * (c.dbPsi[b] * scale)
                  let kind = c.dbKind[b]
                  let own = c.dbOwnerIdx[b]
                  let sub = c.dbSubIdx[b]
                  if kind == MpKindRigid:
                    if c.rViews[own].isDyn:
                      c.rLinImp[own] = c.rLinImp[own] + imp
                      c.rAngImp[own] = c.rAngImp[own] + cross(xb - c.rViews[own].pos, imp)
                      c.rTouched[own] = true
                  elif kind == MpKindSoft:
                    let tv = c.softBinds[own].triVerts[sub]
                    let bw = c.softBinds[own].baryWeights[sub]
                    for k in 0 ..< 3:
                      let vIdx = tv[k]
                      let wv = softs[own].invMass[vIdx]
                      if wv > T(0) and bw[k] > T(0):
                        softs[own].vel[vIdx] = softs[own].vel[vIdx] + imp * (bw[k] * wv)
                  else:
                    let xW = arts[own].xWorld[sub]
                    c.artLinkImp[own][sub] = c.artLinkImp[own][sub] + worldPointWrenchInLink(xW, xb, imp)
            f.scratch.pred[i] = f.scratch.pred[i] + f.scratch.dp[i]

        if f.cfg.granular.enabled:
          applyMacklinGranularFriction(f, false, pool)
          if c.cfg.enableDynamicBoundaryGranular and dbCount > 0:
            applyDynamicBoundaryGranularFriction(c, f, softs, arts, subDt, dbCount, false)

        # 6b. Commit fluid positions & velocities
        for i in 0 ..< nf:
          f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt
          f.pos[i] = f.scratch.pred[i]

      # 6c. Shared boundary-masked surface unity gradient, Thermal/Surface-BC PCG, Darcy & Conservative CSS
      if nf > 0 and (useMar or useInt or useSurfBc or useWet):
        computeSurfaceUnityGrad(
          f, useSlab, pool,
          hasDyn = dbCount > 0,
          dbPos = if dbCount > 0: cast[ptr UncheckedArray[Vec3[T]]](addr c.dbPos[0]) else: nil,
          dbx = if useSlab and dbCount > 0: cast[ptr UncheckedArray[T]](addr c.dbPosX[0]) else: nil,
          dby = if useSlab and dbCount > 0: cast[ptr UncheckedArray[T]](addr c.dbPosY[0]) else: nil,
          dbz = if useSlab and dbCount > 0: cast[ptr UncheckedArray[T]](addr c.dbPosZ[0]) else: nil,
          dbPsi = if dbCount > 0: cast[ptr UncheckedArray[T]](addr c.dbPsi[0]) else: nil,
          dbMax = c.dbSlab.maxSlab,
          dbHasOv = useSlab and dbCount > 0 and c.dbSlab.hasOverflow,
          dbCnt = if useSlab and dbCount > 0: cast[ptr UncheckedArray[int32]](addr c.dbSlab.counts[0]) else: nil,
          dbSlab = if useSlab and dbCount > 0: cast[ptr UncheckedArray[int32]](addr c.dbSlab.slab[0]) else: nil,
          dbOvOff = if useSlab and dbCount > 0: cast[ptr UncheckedArray[int32]](addr c.dbSlab.ovOff[0]) else: nil,
          dbOvIdx = if useSlab and dbCount > 0 and c.dbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr c.dbSlab.ovIdx[0]) else: nil,
          dbOff = if (not useSlab) and dbCount > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.dbOff[0]) else: nil,
          dbIdx = if (not useSlab) and dbCount > 0 and f.scratch.dbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.dbIdx[0]) else: nil,
          computeWallGrad = useWet,
          dbVel = if dbCount > 0 and c.dbVel.len >= dbCount: cast[ptr UncheckedArray[Vec3[T]]](addr c.dbVel[0]) else: nil,
          computeWallVel = useWet and dbCount > 0 and f.hasActiveDynamicWetting(),
        )
      let hasSolidRad = c.cfg.enableSolidThermalCoupling and c.hasAnySolidRadiation()
      let hasSoftSoften = c.cfg.enableSolidThermalCoupling and c.hasAnySoftThermoelastic()
      let contactTherm = c.cfg.enableSolidThermalCoupling and (c.cfg.enableSolidContactConduction or hasFricHeat)
      if contactTherm or hasWear:
        c.gatherSolidThermalEdges(w, subDt)
      if hasSoftSoften:
        c.updateSoftThermoSummaries(softs)
      if nf > 0 and f.hasActiveSoot():
        discard applySootKineticsAndDiffusionSubstep(f, subDt, useSlab, pool)
      if nf > 0 and f.hasActiveThermal():
        if c.cfg.enableSolidThermalCoupling and (dbCount > 0 or contactTherm or hasSolidRad or hasSoftSoften):
          c.lastCoupledThermalIters = applyCoupledThermalImplicitPcg(c, f, subDt, dbCount, useSlab, pool)
          f.lastThermalIters = c.lastCoupledThermalIters
        else:
          f.lastThermalIters = applyThermalImplicitPcg(f, subDt, useSlab, pool)
          c.lastCoupledThermalIters = 0
      elif c.cfg.enableSolidThermalCoupling and (contactTherm or hasSolidRad or hasSoftSoften or c.hasAnyEnabledSolidThermal()) and c.hasAnyEnabledSolidThermal():
        # Slice 24 dry-mode solid thermal solve (nf == 0 or fluid thermal inactive)
        c.lastCoupledThermalIters = applyCoupledThermalImplicitPcg(c, f, subDt, dbCount, useSlab, pool)
        f.lastThermalIters = 0
      else:
        f.lastThermalIters = 0
        c.lastCoupledThermalIters = 0
      # Slice 31: multi-species NCG diffusion & pressure-driven cavitation (no-op when disabled)
      if nf > 0 and f.hasActiveNcg():
        f.lastSpeciesIters = applySpeciesDiffusionImplicitPcg(f, subDt, useSlab, pool)
      if nf > 0 and f.hasActiveBjerknes():
        applySecondaryBjerknesSubstep(f, subDt, useSlab, pool)
      if nf > 0 and f.hasActiveCavitation():
        applyCavitationSubstep(f, subDt, zeroVec3[T](), pool)
      else:
        f.lastThermalIters = 0
        c.lastCoupledThermalIters = 0
      if nf > 0 and f.hasActiveDarcy():
        f.updateDarcyAlpha()
      if nf > 0 and (useMar or useInt):
        applyMarangoniCss(f, subDt, useSlab, pool)
        if dbCount > 0:
          applyCoupledMarangoniSolidReaction(c, f, softs, arts, subDt, dbCount, useSlab)
      if nf > 0 and useWet:
        applyTripleLineWetting(f, subDt, pool, useSlabOverride = (if useSlab: 1 else: 0))
        if dbCount > 0:
          applyCoupledTripleLineWallReaction(c, f, softs, arts, subDt, dbCount, useSlab)

      let useMonolithicVisc = nf > 0 and c.cfg.enableMonolithicViscosity and dbCount > 0 and f.hasActiveImplicitVelocitySolve()
      if useMonolithicVisc:
        # Flush PBF/granular solid impulses before monolithic velocity solve
        for r in 0 ..< nr:
          if c.rTouched[r]:
            let dIdx = int(c.rDenseIdx[r])
            template sim(): untyped = w.arena.sims[dIdx]
            w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + c.rLinImp[r] * sim.invMass
            w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * c.rAngImp[r]
            w.wakeBody(c.rigidBinds[r].handle)
            c.rLinImp[r] = zeroVec3[T]()
            c.rAngImp[r] = zeroVec3[T]()
            c.rTouched[r] = false
        for a in 0 ..< na:
          for l in 0 ..< arts[a].links.len:
            let impL = c.artLinkImp[a][l]
            if lengthSq(impL.ang) > T(0) or lengthSq(impL.lin) > T(0):
              arts[a].applyImpulseFullTree(l, impL)
              c.artLinkImp[a][l] = zeroSpatialVec[T]()
        c.lastMonolithicViscIters = applyMonolithicViscousPcg(c, f, w, softs, arts, subDt, dbCount, useSlab, pool)
        f.lastRheologyIters = c.lastMonolithicViscIters
      elif nf > 0 and f.hasActiveImplicitVelocitySolve():
        f.lastRheologyIters = applyRheologyImplicitPcg(f, subDt, useSlab, pool)
        c.lastMonolithicViscIters = 0
      else:
        f.lastRheologyIters = 0
        c.lastMonolithicViscIters = 0
      if nf > 0 and dbCount > 0 and c.hasActivePorousRigid():
        applyPorousRigidDarcyDrag(c, f, w, subDt, dbCount, useSlab, c.cfg.porousUseJacobi)
      if nf > 0 and dbCount > 0 and c.hasActivePorousSoft():
        applyPorousSoftDarcyDrag(c, f, softs, subDt, dbCount, useSlab, c.cfg.porousUseJacobi)
      if nf > 0 and dbCount > 0 and c.hasActivePorousArt():
        applyPorousArtDarcyDrag(c, f, arts, subDt, dbCount, useSlab, c.cfg.porousUseJacobi)
      if nf > 0 and c.cfg.enableFluidXsphCohesion:
        applyUnifiedFluidXsphCohesion(f, subDt, useSlab, pool)

      # 7. Opt-in Akinci (2013) Surface Tension (Cohesion + Curvature, Slab & CSR aware)
      if c.cfg.surfaceTensionGamma > T(0) and nf > 0:
        let pMassPtr = if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil
        let phaseIdPtr = if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil
        let phasesPtr = if f.isMultiphase and f.phases.len > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil
        let ffOffPtr = if not useSlab and f.scratch.ffOff.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil
        let ffIdxPtr = if not useSlab and f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil
        let ffCntPtr = if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]) else: nil
        let ffSlabPtr = if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]) else: nil
        let ffOvOffPtr = if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]) else: nil
        let ffOvIdxPtr = if useSlab and f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil

        if c.cfg.useSurfaceCurvature:
          var snCtx = SurfNormCtx[T](
            m: f.particleMass, invRho0: invRho0,
            isMultiphase: f.isMultiphase, useSlab: useSlab, ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
            ffMax: f.scratch.ffSlab.maxSlab, kernel: f.kernel,
            pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
            rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
            pMass: pMassPtr, phaseId: phaseIdPtr, phases: phasesPtr,
            ffOff: ffOffPtr, ffIdx: ffIdxPtr,
            ffCnt: ffCntPtr, ffSlab: ffSlabPtr, ffOvOff: ffOvOffPtr, ffOvIdx: ffOvIdxPtr,
            normals: cast[ptr UncheckedArray[Vec3[T]]](addr c.surfNormals[0]),
          )
          if pool != nil: pool[].parallelFor(nf, 32, surfNormWorker[T], addr snCtx)
          else: surfNormWorker[T](0, nf, addr snCtx)
        var stCtx = SurfTensionCtx[T](
          m: f.particleMass, rho0: f.cfg.restDensity, gamma: c.cfg.surfaceTensionGamma, dt: subDt,
          useCurv: c.cfg.useSurfaceCurvature, isMultiphase: f.isMultiphase,
          useSlab: useSlab, ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
          ffMax: f.scratch.ffSlab.maxSlab, kernel: f.kernel,
          pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
          rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
          pMass: pMassPtr, phaseId: phaseIdPtr, phases: phasesPtr,
          normals: cast[ptr UncheckedArray[Vec3[T]]](addr c.surfNormals[0]),
          ffOff: ffOffPtr, ffIdx: ffIdxPtr,
          ffCnt: ffCntPtr, ffSlab: ffSlabPtr, ffOvOff: ffOvOffPtr, ffOvIdx: ffOvIdxPtr,
          dvOut: cast[ptr UncheckedArray[Vec3[T]]](addr c.hydroDv[0]),
        )
        if pool != nil: pool[].parallelFor(nf, 32, surfTensionWorker[T], addr stCtx)
        else: surfTensionWorker[T](0, nf, addr stCtx)
        for i in 0 ..< nf:
          f.vel[i] = f.vel[i] + c.hydroDv[i]

      # 8. Opt-in Central Monaghan-Cleary Boundary Viscosity & Akinci (2013) Fluid-Solid Adhesion
      # Canonical ascending-i loop guarantees exact P & L conservation and T=1..8 bitwise determinism
      let doVisc = (not useMonolithicVisc) and c.cfg.boundaryViscosity > T(0) and dbCount > 0
      let doAdh = c.cfg.adhesionBeta > T(0) and dbCount > 0
      if doVisc or doAdh:
        let h = f.kernel.h; let h2 = f.kernel.h2
        let eps2 = T(0.01) * h2
        for i in 0 ..< nf:
          let xi = f.pos[i]
          let vi = f.vel[i]
          # Trap 4: per-particle mass/invMass/restDensity in multiphase mode
          let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
          let invMi = if f.isMultiphase: f.pInvMass[i] else: invM
          let rho0i = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
          let rhoi = max(f.scratch.rho[i], T(0.5) * rho0i)
          var dvi = zeroVec3[T]()
          let nB =
            if useSlab:
              max(1, int(c.dbSlab.counts[i]) + (if c.dbSlab.hasOverflow: int(c.dbSlab.ovOff[i + 1] - c.dbSlab.ovOff[i]) else: 0))
            else:
              max(1, int(f.scratch.dbOff[i + 1] - f.scratch.dbOff[i]))

          template processDbBoundary(bIdx: int32) =
            let xb = c.dbPos[bIdx]
            let xib = xi - xb
            let r2 = lengthSq(xib)
            if r2 < h2 and r2 > T(1e-24):
              let r = sqrt(r2)
              let psiB = c.dbPsi[bIdx]
              let kind = c.dbKind[bIdx]
              let own = c.dbOwnerIdx[bIdx]
              let sub = c.dbSubIdx[bIdx]
              var impFluid = zeroVec3[T]()

              if doVisc:
                var vb = c.dbVel[bIdx]
                if kind == MpKindRigid and c.rViews[own].isDyn:
                  let vCur = c.rVel[own] + c.rLinImp[own] * c.rViews[own].invMass
                  let wCur = c.rOmega[own] + c.rViews[own].invInertiaWorld * c.rAngImp[own]
                  vb = vCur + cross(wCur, xb - c.rViews[own].pos)
                let vib = (vi + dvi) - vb
                let gradW = evalGradW(f.kernel, xib, r)
                let vDotX = dot(vib, xib)
                let coeff = subDt * c.cfg.boundaryViscosity * mi * psiB * (T(2) * h / (rhoi + rho0i)) / (r2 + eps2)
                var jVisc = gradW * (coeff * vDotX)
                var wSolid = T(0)
                let eHat = xib * (T(1) / r)
                if kind == MpKindRigid and c.rViews[own].isDyn:
                  let rn = cross(xb - c.rViews[own].pos, eHat)
                  wSolid = c.rViews[own].invMass + dot(rn, c.rViews[own].invInertiaWorld * rn)
                elif kind == MpKindSoft:
                  let tv = c.softBinds[own].triVerts[sub]
                  let bw = c.softBinds[own].baryWeights[sub]
                  for k in 0 ..< 3: wSolid += softs[own].invMass[tv[k]] * bw[k] * bw[k]
                elif kind == MpKindArt:
                  let wE = worldPointWrenchInLink(arts[own].xWorld[sub], xb, eHat)
                  wSolid = quadFormMat6(c.artKDiag[own][sub], wE)
                let wPair = invMi + wSolid
                if wPair > T(0):
                  let maxJ = abs(dot(vib, eHat)) / (wPair * T(nB))
                  let jLen = length(jVisc)
                  if jLen > maxJ and jLen > T(1e-24):
                    jVisc = jVisc * (maxJ / jLen)
                impFluid = impFluid + jVisc

              if doAdh:
                let aVal = evalAdhesionA(r, h)
                if aVal > T(0):
                  let jAdh = xib * (-subDt * c.cfg.adhesionBeta * mi * psiB * aVal / r)
                  impFluid = impFluid + jAdh

              if lengthSq(impFluid) > T(0):
                dvi = dvi + impFluid * invMi
                let impSolid = -impFluid
                if kind == MpKindRigid:
                  if c.rViews[own].isDyn:
                    c.rLinImp[own] = c.rLinImp[own] + impSolid
                    c.rAngImp[own] = c.rAngImp[own] + cross(xb - c.rViews[own].pos, impSolid)
                    c.rTouched[own] = true
                elif kind == MpKindSoft:
                  let tv = c.softBinds[own].triVerts[sub]
                  let bw = c.softBinds[own].baryWeights[sub]
                  for k in 0 ..< 3:
                    let vIdx = tv[k]
                    let wv = softs[own].invMass[vIdx]
                    if wv > T(0) and bw[k] > T(0):
                      softs[own].vel[vIdx] = softs[own].vel[vIdx] + impSolid * (bw[k] * wv)
                else:
                  let xW = arts[own].xWorld[sub]
                  c.artLinkImp[own][sub] = c.artLinkImp[own][sub] + worldPointWrenchInLink(xW, xb, impSolid)

          if useSlab:
            let dCnt = int(c.dbSlab.counts[i])
            let dBase = i * int(c.dbSlab.maxSlab)
            for dk in 0 ..< dCnt: processDbBoundary(c.dbSlab.slab[dBase + dk])
            if c.dbSlab.hasOverflow:
              for e in int(c.dbSlab.ovOff[i]) ..< int(c.dbSlab.ovOff[i + 1]): processDbBoundary(c.dbSlab.ovIdx[e])
          else:
            let ds = f.scratch.dbOff[i]; let de = f.scratch.dbOff[i + 1]
            for e in ds ..< de: processDbBoundary(f.scratch.dbIdx[e])
          f.vel[i] = f.vel[i] + dvi

      # 8b. Slice 33: far-field monopole acoustic probes & Schenke-conservative erosion (Traps 2 & 3)
      if nf > 0 and f.hasActiveCavitation():
        if c.acousticProbes.len > 0:
          depositCavitationAcousticProbes(c, f)
        if dbCount > 0:
          applyCavitationErosion(c, f, softs, dbCount, useSlab)
          applyCoupledCavitationImpulse(c, f, w, softs, arts, dbCount, useSlab)
        # Slice 38 (Trap 4): project cavitation monopole loads onto elastic walls BEFORE zeroing
        if c.elasticWalls.len > 0:
          stepCouplerElasticWalls(c, f, subDt, projectCavitation = true)
        if f.cavAcImpulseSigned.len == nf:
          for i in 0 ..< nf:
            f.cavAcImpulse[i] = T(0)
            f.cavEAvail[i] = T(0)
            f.cavAcImpulseSigned[i] = T(0)
            f.cavEAcoustic[i] = T(0)
            f.cavSPeak[i] = T(0)
            f.cavTPeakRel[i] = T(0)
      elif c.elasticWalls.len > 0:
        # Slice 38 (Trap 4): unconditional free ring-down / diffuse feedback / external radiation
        stepCouplerElasticWalls(c, f, subDt, projectCavitation = false)

      # 9. Apply accumulated rigid & articulation impulses
      for r in 0 ..< nr:
        if c.rTouched[r]:
          let dIdx = int(c.rDenseIdx[r])
          template sim(): untyped = w.arena.sims[dIdx]
          w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + c.rLinImp[r] * sim.invMass
          w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * c.rAngImp[r]
          w.wakeBody(c.rigidBinds[r].handle)
          c.rLinImp[r] = zeroVec3[T]()
          c.rAngImp[r] = zeroVec3[T]()
          c.rTouched[r] = false
      for a in 0 ..< na:
        for l in 0 ..< arts[a].links.len:
          let impL = c.artLinkImp[a][l]
          if lengthSq(impL.ang) > T(0) or lengthSq(impL.lin) > T(0):
            arts[a].applyImpulseFullTree(l, impL)
        arts[a].forwardKinematics()

      c.simTime += float64(subDt)

  finally:
    w.cfg.gravity = wSavedGrav

proc stepMultiPhysics*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; f: var PbfFluidSystem[T]; w: var PhysicsWorld[T];
  softs: var openArray[SoftBody[T]]; arts: var openArray[Articulation[T]];
  gravity: Vec3[T]; dt: T;
) =
  stepMultiPhysicsImpl(c, f, w, softs, arts, gravity, dt, nil)

proc stepMultiPhysicsParallel*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; f: var PbfFluidSystem[T]; w: var PhysicsWorld[T];
  softs: var openArray[SoftBody[T]]; arts: var openArray[Articulation[T]];
  gravity: Vec3[T]; dt: T; pool: var ForkJoinPool;
) =
  stepMultiPhysicsImpl(c, f, w, softs, arts, gravity, dt, addr pool)

proc multiPhysicsStateHash*[T: SomeFloat](
  f: PbfFluidSystem[T]; w: PhysicsWorld[T];
  softs: openArray[SoftBody[T]]; arts: openArray[Articulation[T]];
): uint64 =
  var h = initStateHasher()
  h.updateUint64(fluidStateHash(f))
  h.updateUint64(worldStateHash(w))
  for s in 0 ..< softs.len:
    h.update(softs[s].origin)
    for i in 0 ..< softs[s].localPos.len:
      h.update(softs[s].localPos[i])
      h.update(softs[s].vel[i])
  for a in 0 ..< arts.len:
    h.update(arts[a].basePos)
    h.update(arts[a].baseRot)
    h.update(arts[a].baseVel.ang)
    h.update(arts[a].baseVel.lin)
    for j in 0 ..< arts[a].q.len: h.update(arts[a].q[j])
    for j in 0 ..< arts[a].dq.len: h.update(arts[a].dq[j])
  h.finish()


proc prepareCoupledNeighbors*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: var PbfFluidSystem[T];
  w: PhysicsWorld[T];
  softs: openArray[SoftBody[T]];
  arts: var seq[Articulation[T]];
) =
  ## Refreshes solid views, dynamic-boundary SoA, and fluid/dynamic neighbor lists
  ## at the current positions without advancing time.
  let nf = f.pos.len
  let nr = c.rigidBinds.len
  let ns = min(c.softBinds.len, softs.len)
  let na = min(c.artBinds.len, arts.len)
  if nf == 0: return
  if c.rDenseIdx.len != nr:
    c.rDenseIdx.setLen(nr); c.rViews.setLen(nr); c.rVel.setLen(nr); c.rOmega.setLen(nr)
    c.rLinImp.setLen(nr); c.rAngImp.setLen(nr); c.rTouched.setLen(nr)
  if c.sViews.len != ns: c.sViews.setLen(ns)
  if c.aViews.len != na: c.aViews.setLen(na)
  var totalDb = 0
  for r in 0 ..< nr: totalDb += c.rigidBinds[r].localPts.len
  for s in 0 ..< ns: totalDb += c.softBinds[s].triVerts.len
  for a in 0 ..< na:
    for l in 0 ..< c.artBinds[a].links.len: totalDb += c.artBinds[a].links[l].localPts.len
  if c.dbPos.len != totalDb:
    c.dbPos.setLen(totalDb); c.dbPosX.setLen(totalDb); c.dbPosY.setLen(totalDb); c.dbPosZ.setLen(totalDb)
    c.dbVel.setLen(totalDb); c.dbPsi.setLen(totalDb)
    c.dbKind.setLen(totalDb); c.dbOwnerIdx.setLen(totalDb); c.dbSubIdx.setLen(totalDb)
  if c.hasDynHetThermal and c.dbCond.len != totalDb:
    c.dbCond.setLen(totalDb); c.dbRobinH.setLen(totalDb); c.dbFlux.setLen(totalDb)
    c.dbNormal.setLen(totalDb); c.dbHet.setLen(totalDb); c.dbSampleIdx.setLen(totalDb)
  if not c.dynGridInit or c.dynGrid.tableSize < totalDb * 2:
    c.dynGrid = initFluidHashGrid[T](f.kernel.h, max(64, totalDb))
    if f.scratch.dbIdx.len < nf * 64: f.scratch.dbIdx = newSeqOfCap[int32](nf * 64)
    c.dynGridInit = true

  var dbCount = 0
  for r in 0 ..< nr:
    let dIdx = w.arena.denseIndex(c.rigidBinds[r].handle)
    c.rDenseIdx[r] = int32(dIdx)
    if dIdx < 0:
      c.rViews[r] = MpRigidView[T](isDyn: false)
      continue
    let sim = w.arena.sims[dIdx]
    let st = w.arena.states[dIdx]
    c.rViews[r] = MpRigidView[T](
      isDyn: sim.kind == btDynamic and sim.invMass > T(0),
      pos: sim.pos, invMass: sim.invMass, invInertiaWorld: sim.invInertiaWorld,
    )
    c.rVel[r] = st.linVel; c.rOmega[r] = st.angVel
    for k in 0 ..< c.rigidBinds[r].localPts.len:
      let rOff = rotate(sim.rot, c.rigidBinds[r].localPts[k])
      let xb = sim.pos + rOff
      c.dbPos[dbCount] = xb
      c.dbPosX[dbCount] = xb.x; c.dbPosY[dbCount] = xb.y; c.dbPosZ[dbCount] = xb.z
      c.dbVel[dbCount] = st.linVel + cross(st.angVel, rOff)
      c.dbPsi[dbCount] = c.rigidBinds[r].psi[k]
      c.dbKind[dbCount] = MpKindRigid
      c.dbOwnerIdx[dbCount] = int32(r)
      c.dbSubIdx[dbCount] = int32(k)
      inc dbCount

  for s in 0 ..< ns:
    let insetDist = c.softBinds[s].insetDistance
    for k in 0 ..< c.softBinds[s].triVerts.len:
      let tv = c.softBinds[s].triVerts[k]
      let bw = c.softBinds[s].baryWeights[k]
      let p0 = softs[s].origin + softs[s].localPos[tv[0]]
      let p1 = softs[s].origin + softs[s].localPos[tv[1]]
      let p2 = softs[s].origin + softs[s].localPos[tv[2]]
      var xb = p0 * bw[0] + p1 * bw[1] + p2 * bw[2]
      if insetDist > T(0):
        let n = cross(p1 - p0, p2 - p0)
        let nl = length(n)
        if nl > T(1e-12): xb = xb - n * (insetDist / nl)
      let vb = softs[s].vel[tv[0]] * bw[0] + softs[s].vel[tv[1]] * bw[1] + softs[s].vel[tv[2]] * bw[2]
      c.dbPos[dbCount] = xb
      c.dbPosX[dbCount] = xb.x; c.dbPosY[dbCount] = xb.y; c.dbPosZ[dbCount] = xb.z
      c.dbVel[dbCount] = vb; c.dbPsi[dbCount] = c.softBinds[s].restPsi[k]
      c.dbKind[dbCount] = MpKindSoft; c.dbOwnerIdx[dbCount] = int32(s); c.dbSubIdx[dbCount] = int32(k)
      inc dbCount

  for a in 0 ..< na:
    arts[a].forwardKinematics()
    for lIdx in 0 ..< c.artBinds[a].links.len:
      let xW = arts[a].xWorld[lIdx]
      let eT = transpose(xW.E)
      for k in 0 ..< c.artBinds[a].links[lIdx].localPts.len:
        let xb = xW.r + eT * c.artBinds[a].links[lIdx].localPts[k]
        let vb = linkPointVelocityWorld(xW, arts[a].v[lIdx], xb)
        c.dbPos[dbCount] = xb
        c.dbPosX[dbCount] = xb.x; c.dbPosY[dbCount] = xb.y; c.dbPosZ[dbCount] = xb.z
        c.dbVel[dbCount] = vb; c.dbPsi[dbCount] = c.artBinds[a].links[lIdx].psi[k]
        c.dbKind[dbCount] = MpKindArt; c.dbOwnerIdx[dbCount] = int32(a); c.dbSubIdx[dbCount] = int32(lIdx)
        inc dbCount

  f.prepareFluidNeighbors()
  let useSlab = c.cfg.useSlabSimd and f.cfg.kernelKind == fkWendlandC2 and f.cfg.solverMode == psmJacobi
  if useSlab:
    let ms = max(1'i32, c.cfg.slabMaxPerParticle)
    c.dbSlab.reserveSlab(nf, ms)
    if dbCount > 0:
      c.dynGrid.rebuildFluidGridSoa(
        c.dbPosX.toOpenArray(0, dbCount - 1),
        c.dbPosY.toOpenArray(0, dbCount - 1),
        c.dbPosZ.toOpenArray(0, dbCount - 1),
      )
      queryFluidNeighborsSlab(c.dynGrid, f.scratch.predX.toOpenArray(0, nf - 1), f.scratch.predY.toOpenArray(0, nf - 1), f.scratch.predZ.toOpenArray(0, nf - 1), f.kernel.h, false, c.dbSlab)
    else:
      c.dbSlab.active = false; c.dbSlab.hasOverflow = false
  else:
    if dbCount > 0:
      c.dynGrid.rebuildFluidGrid(c.dbPos.toOpenArray(0, dbCount - 1))
      c.dynGrid.queryFluidNeighbors(f.scratch.pred.toOpenArray(0, nf - 1), c.dbPos.toOpenArray(0, dbCount - 1), f.kernel.h, false, f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx)
    else:
      f.scratch.dbOff.setLen(nf + 1)
      for i in 0 .. nf: f.scratch.dbOff[i] = 0'i32
      f.scratch.dbIdx.setLen(0)

proc dynamicBoundaryCount*[T: SomeFloat](c: MultiPhysicsCoupler[T]): int {.inline.} =
  c.dbPos.len

proc flushRigidImpulses*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; w: var PhysicsWorld[T]
) =
  for r in 0 ..< c.rDenseIdx.len:
    if c.rTouched[r] and c.rViews[r].isDyn:
      let dIdx = int(c.rDenseIdx[r])
      w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + c.rLinImp[r] * c.rViews[r].invMass
      w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + c.rViews[r].invInertiaWorld * c.rAngImp[r]
      c.rLinImp[r] = zeroVec3[T]()
      c.rAngImp[r] = zeroVec3[T]()
      c.rTouched[r] = false


# ==============================================================================
# Slice 34: Cold-Wall Thermophoretic Soot Fouling -> Spectral Enclosure Sync
# ==============================================================================

func patchPointDistSq[T: SomeFloat](p: RadiativePatch[T]; pt: Vec3[T]): float64 {.inline.} =
  case p.kind
  of rpkQuad:
    let loc = rotate(conj(p.worldXform.rotation), pt - p.worldXform.translation)
    let cx = clamp(loc.x, -p.hx, p.hx)
    let cy = clamp(loc.y, -p.hy, p.hy)
    let dx = float64(loc.x - cx); let dy = float64(loc.y - cy); let dz = float64(loc.z)
    dx * dx + dy * dy + dz * dz
  of rpkDisc:
    let loc = rotate(conj(p.worldXform.rotation), pt - p.worldXform.translation)
    let r2 = float64(loc.x * loc.x + loc.y * loc.y)
    let rad = float64(p.radius)
    var dx = 0.0; var dy = 0.0
    if r2 > rad * rad and r2 > 1e-24:
      let s = rad / sqrt(r2)
      dx = float64(loc.x) * (1.0 - s)
      dy = float64(loc.y) * (1.0 - s)
    let dz = float64(loc.z)
    dx * dx + dy * dy + dz * dz
  of rpkTriangle:
    let c = (p.v0 + p.v1 + p.v2) * T(1.0 / 3.0)
    float64(lengthSq(pt - c))
  of rpkSphere:
    let dr = float64(length(pt - p.worldXform.translation) - p.radius)
    dr * dr

proc syncWallSootFoulingToEnclosure*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: PbfFluidSystem[T];
  enc: var DynamicRadiativeEnclosure[T];
) =
  ## Slice 34 (Trap 6): Maps deposited static-boundary soot fouling volume f.sbFoulVol
  ## onto the nearest active DynamicRadiativeEnclosure patches' sootFoulThickness = V / A.
  ## Zero heap allocations; subsequent refreshDynamicRadiativeEnclosure detects foulDirtyEps automatically.
  discard c
  let nP = enc.patches.len
  if nP == 0 or f.sbFoulVol.len == 0 or f.sbFoulVol.len != f.staticBoundaryPos.len:
    return
  for pi in 0 ..< nP:
    enc.patches[pi].sootFoulThickness = T(0)
  for b in 0 ..< f.sbFoulVol.len:
    let vol = f.sbFoulVol[b]
    if vol <= T(0): continue
    let bp = f.staticBoundaryPos[b]
    var bestP = -1
    var bestD2 = Inf
    for pi in 0 ..< nP:
      if enc.patches[pi].area <= T(MinActiveRadiativePatchArea): continue
      let d2 = patchPointDistSq(enc.patches[pi], bp)
      if d2 < bestD2:
        bestD2 = d2
        bestP = pi
    if bestP >= 0:
      enc.patches[bestP].sootFoulThickness =
        enc.patches[bestP].sootFoulThickness + vol / max(enc.patches[bestP].area, T(1e-12))
