## Zero-allocation 3D XPBD-PBF Fluid Solver parameterized over `T: SomeFloat`.
##
## Features:
## - Power-of-two bitmask `FluidHashGrid[T]` with:
##   - Single-pass `ContigSlab` (`FluidSlabNeighbors`) + bucket-contiguous SoA +
##     Morton cell-cache + 4-wide `Simd4` distance filter + deterministic overflow CSR
##   - Thread-safe 2-pass parallel CSR neighbor search (legacy/coupling path)
## - Fused r-cancelled Wendland C2 `Simd4` workers (Pass A, Pass B, VortCurl, VortXSPH)
##   with canonical binary-tree `hsum4` reduction (`SSE2 == AVX2 == ORC`)
## - Variational unilateral XPBD-PBF (`lambda_b = 0`, zero warm-start) in Jacobi
##   (`omega = 0.50`, default, bitwise-exact `T = 1..8`) and opt-in serial Gauss-Seidel
## - XSPH viscosity + volume-scaled Macklin & Muller (2013) vorticity confinement
## - Bitwise-identical `step` and `stepParallel` via Cartograph `ForkJoinPool`
## - Canonical `fluidStateHash` via `determinism.nim` `StateHasher`

import std/math
import ../math/[vec3, morton3d, simd4]
import ../determinism
import ../parallel/[pool, radix_sort]
import ./kernels
import ./boundary
import ./rheology

type
  PbfSolverMode* = enum
    psmJacobi        ## Default: variational XPBD Jacobi (omega = 0.50), bitwise-exact T=1..8
    psmGaussSeidel   ## Opt-in serial Gauss-Seidel (omega = 1.0)

  PbfCflMode* = enum
    pcmFrameLevel    ## Design A (default): nSub = clamp(ceil(dt / dtCfl), minSub, maxSub), uniform subDt
    pcmMidFrame      ## Design B (opt-in): dynamic tRem loop recomputing dtCfl before each substep

  FluidPhaseDef*[T: SomeFloat] = object
    restDensity*: T        ## e.g. 1000.0 (water), 500.0 (oil), 5000.0 (heavy liquid)
    xsphViscosity*: T      ## Per-phase XSPH coefficient c_p >= 0
    vorticityEps*: T       ## Per-phase vorticity confinement eps_p >= 0
    rheology*: FluidRheologyDef[T]  ## Default: defaultRheology[T]() (kind = rkNone)
    thermal*: ThermalPhaseDef[T]           ## Default: defaultThermalPhase[T]() (enabled = false)
    thermalVisc*: ThermalViscDef[T]        ## Default: defaultThermalVisc[T]() (kind = tvkNone)
    buoyancy*: ThermalBuoyancyDef[T]       ## Default: defaultThermalBuoyancy[T]() (tbkNone)
    marangoni*: MarangoniDef[T]            ## Default: defaultMarangoni[T]() (mkNone)
    thermalSurfaceBc*: ThermalSurfaceBcDef[T] ## Default: defaultThermalSurfaceBc[T]() (disabled)
    darcy*: DarcyPorousDef[T]              ## Default: defaultDarcyPorous[T]() (dpkNone); construct via default* helpers so nested defaults are non-zero
    wetting*: WettingModel[T]              ## Default: defaultWettingModel[T]() (enabled = false)
    participatingMedia*: ParticipatingMediaDef[T] ## Slice 28: default pmkNone (participating radiation disabled)
    boiling*: NukiyamaBoilingDef[T]               ## Slice 29: default disabled
    vaporPlume*: VaporPlumeDef[T]                 ## Slice 29: default disabled
    vaporOptical*: VaporOpticalDef[T]             ## Slice 29: default disabled
    ncg*: NcgMixtureDef[T]                        ## Slice 31: default disabled (multi-species NCG)
    cavitation*: CavitationDef[T]                 ## Slice 31: default disabled (pressure-driven cavitation)
    sootOptical*: SootOpticalDef[T]               ## Slice 32: default disabled (soot kinetics & optics)
    particleCloud*: ParticleCloudOpticalDef[T]    ## Slice 32: default disabled (Rayleigh-Mie-Geometric cloud)
    twoStepComb*: TwoStepCombustionDef[T]         ## Slice 34: default disabled (2-step hydrocarbon-CO-CO2 kinetics)
    sootThermophoresis*: SootThermophoresisDef[T] ## Slice 34: default disabled (Talbot 1980 soot thermophoresis)
    wallSootThermal*: SootFoulingThermalDef[T]    ## Slice 35: default disabled (porous soot deposit thermal resistance)
    wallSootOxidation*: WallSootOxidationDef[T]   ## Slice 35: default disabled (hot-wall oxidative soot burn-off)
    bubbleCloudAcoustics*: BubbleCloudAcousticsDef[T] ## Slice 35: default disabled (Commander-Prosperetti/Wood bubble cloud)
    bjerknes*: BjerknesDef[T]                     ## Slice 35: default disabled (Secondary Bjerknes inter-bubble coupling)
    wallSootSpallation*: WallSootSpallationDef[T] ## Slice 36: default disabled (wall-cake shear erosion & spallation)
    flakeTransport*: FlakeTransportDef[T]         ## Slice 37: default disabled (spalled flake settling & re-deposition)
    flakePbe*: FlakePbeDef[T]                     ## Slice 38: default disabled (Smoluchowski/MPRK22 flake population balance)
    bedResuspension*: BedResuspensionDef[T]       ## Slice 38: default disabled (Shields bed-load resuspension)

  PbfConfig*[T: SomeFloat] = object
    restDensity*: T           ## Default: 1000.0 kg/m^3
    particleSpacing*: T       ## Default: 0.05 m
    supportScale*: T          ## Default: 2.1 (H = supportScale * particleSpacing)
    kernelKind*: FluidKernelKind  ## Default: fkWendlandC2
    solverMode*: PbfSolverMode    ## Default: psmJacobi
    substeps*: int            ## Default: 2
    iterations*: int          ## Default: 6
    jacobiOmega*: T           ## Default: 0.50
    compliance*: T            ## Default: 0.0 (incompressible XPBD-PBF)
    relaxationEps*: T         ## Default: 1e-6 (f32) / 1e-12 (f64)
    xsphViscosity*: T         ## Default: 0.02
    vorticityEps*: T          ## Default: 0.01 (0 disables vorticity confinement)
    gravity*: Vec3[T]         ## Default: (0, -9.81, 0)
    enableDomainClamp*: bool  ## Optional safety AABB clamp (default: false)
    domainMin*, domainMax*: Vec3[T]
    mortonSortInterval*: int  ## Default: 0 (disabled). Recommended: 8 for N >= 4,096.
    useSlabSimd*: bool        ## Default: true (ContigSlab + fused Wendland C2 Simd4 fast path)
    slabMaxPerParticle*: int32 ## Default: 96 (fixed-stride slab width before CSR overflow)
    enableCfl*: bool          ## Default: false (opt-in deterministic CFL adaptive substepping)
    cflFactor*: T             ## Default: 0.45
    cflMinSubsteps*: int      ## Default: 1
    cflMaxSubsteps*: int      ## Default: 16
    cflMode*: PbfCflMode      ## Default: pcmFrameLevel
    rheology*: FluidRheologyDef[T]      ## Default: defaultRheology[T]() (rkNone)
    rheologyMaxIters*: int              ## Default: 40
    rheologyTol*: T                     ## Default: 1e-5 (f32) / 1e-9 (f64)
    granular*: GranularFrictionDef[T]   ## Default: defaultGranularFriction[T]() (disabled)
    thermal*: ThermalPhaseDef[T]        ## Default: defaultThermalPhase[T]() (disabled)
    thermalVisc*: ThermalViscDef[T]     ## Default: defaultThermalVisc[T]() (tvkNone)
    thermalMaxIters*: int               ## Default: 60
    thermalTol*: T                      ## Default: 1e-6 (f32) / 1e-12 (f64)
    thermalPicardIters*: int            ## Default: 6 (conservative Newton-Picard latent heat/radiation)
    buoyancy*: ThermalBuoyancyDef[T]       ## Default: defaultThermalBuoyancy[T]() (tbkNone)
    marangoni*: MarangoniDef[T]            ## Default: defaultMarangoni[T]() (mkNone)
    thermalSurfaceBc*: ThermalSurfaceBcDef[T] ## Default: defaultThermalSurfaceBc[T]() (disabled)
    darcy*: DarcyPorousDef[T]              ## Default: defaultDarcyPorous[T]() (dpkNone)
    multiPhysicsCfl*: MultiPhysicsCflDef[T] ## Default: defaultMultiPhysicsCfl[T]() (all flags false)
    participatingMedia*: ParticipatingMediaDef[T] ## Slice 28: default pmkNone (participating radiation disabled)
    boiling*: NukiyamaBoilingDef[T]               ## Slice 29: default disabled
    vaporPlume*: VaporPlumeDef[T]                 ## Slice 29: default disabled
    vaporOptical*: VaporOpticalDef[T]             ## Slice 29: default disabled
    ncg*: NcgMixtureDef[T]                        ## Slice 31: default disabled (multi-species NCG)
    cavitation*: CavitationDef[T]                 ## Slice 31: default disabled (pressure-driven cavitation)
    sootOptical*: SootOpticalDef[T]               ## Slice 32: default disabled (soot kinetics & optics)
    particleCloud*: ParticleCloudOpticalDef[T]    ## Slice 32: default disabled (Rayleigh-Mie-Geometric cloud)
    twoStepComb*: TwoStepCombustionDef[T]         ## Slice 34: default disabled (2-step hydrocarbon-CO-CO2 kinetics)
    sootThermophoresis*: SootThermophoresisDef[T] ## Slice 34: default disabled (Talbot 1980 soot thermophoresis)
    wallSootThermal*: SootFoulingThermalDef[T]    ## Slice 35: default disabled (porous soot deposit thermal resistance)
    wallSootOxidation*: WallSootOxidationDef[T]   ## Slice 35: default disabled (hot-wall oxidative soot burn-off)
    bubbleCloudAcoustics*: BubbleCloudAcousticsDef[T] ## Slice 35: default disabled (Commander-Prosperetti/Wood bubble cloud)
    bjerknes*: BjerknesDef[T]                     ## Slice 35: default disabled (Secondary Bjerknes inter-bubble coupling)
    wallSootSpallation*: WallSootSpallationDef[T] ## Slice 36: default disabled (wall-cake shear erosion & spallation)
    flakeTransport*: FlakeTransportDef[T]         ## Slice 37: default disabled (spalled flake settling & re-deposition)
    flakePbe*: FlakePbeDef[T]                     ## Slice 38: default disabled (Smoluchowski/MPRK22 flake population balance)
    bedResuspension*: BedResuspensionDef[T]       ## Slice 38: default disabled (Shields bed-load resuspension)

  FluidHashGrid*[T: SomeFloat] = object
    invH*: T
    tableSize*: int
    mask*: uint32
    cellStarts*: seq[int32]
    entries*: seq[int32]
    cellIdx*: seq[int32]
    posX*, posY*, posZ*: seq[T]  ## Bucket-contiguous SoA coordinates (populated by rebuildFluidGridSoa)

  FluidSlabNeighbors* = object
    maxSlab*: int32
    counts*, slab*: seq[int32]
    ovCounts*, ovOff*, ovIdx*: seq[int32]
    hasOverflow*: bool
    active*: bool

  PbfScratch*[T: SomeFloat] = object
    pred*, dp*, vort*: seq[Vec3[T]]
    lam*, dLam*, rho*, vortMag*: seq[T]
    ffCounts*, ffOff*, ffIdx*: seq[int32]
    sbCounts*, sbOff*, sbIdx*: seq[int32]
    dbCounts*, dbOff*, dbIdx*: seq[int32]
    # ContigSlab + SoA scratch (Slice 17)
    predX*, predY*, predZ*: seq[T]
    velX*, velY*, velZ*: seq[T]
    dpX*, dpY*, dpZ*: seq[T]
    vortX*, vortY*, vortZ*: seq[T]
    sbPosX*, sbPosY*, sbPosZ*: seq[T]
    ffSlab*, sbSlab*: FluidSlabNeighbors
    # Morton sort scratch
    mortonEntries*: seq[tuple[key: uint64, idx: int32]]
    mortonRadixScratch*: seq[tuple[key: uint64, idx: int32]]
    mortonTmpPos*: seq[Vec3[T]]
    mortonTmpVel*: seq[Vec3[T]]
    mortonTmpIds*: seq[int32]
    mortonTmpPhaseId*: seq[uint16]
    mortonTmpMass*: seq[T]
    mortonTmpInvMass*: seq[T]
    # Lazily reserved Weiler (2018) Block-Jacobi PCG rheology scratch (Slice 19)
    rheoGdot*, rheoMuEff*, rheoVol*: seq[T]
    rheoDiagInv*: seq[SymMat3[T]]
    pcgVx*, pcgVy*, pcgVz*: seq[T]
    pcgBx*, pcgBy*, pcgBz*: seq[T]
    pcgRx*, pcgRy*, pcgRz*: seq[T]
    pcgZx*, pcgZy*, pcgZz*: seq[T]
    pcgPx*, pcgPy*, pcgPz*: seq[T]
    pcgApx*, pcgApy*, pcgApz*: seq[T]
    pcgChunkSums*: seq[T]
    # Lazily reserved Thermal & Phase-Change PCG scratch (Slice 20)
    thermB*, thermDiag*, thermDt*, thermR*, thermZ*, thermP*, thermAp*: seq[T]
    thermCeFF*, thermTStar*, thermH0*, thermHCur*: seq[T]
    mortonTmpTemp*, mortonTmpEnthalpy*, mortonTmpLiquidFrac*, mortonTmpVaporFrac*: seq[T]
    # Lazily reserved Surface Unity Gradient, CSS Marangoni & Thermal Expansion scratch (Slice 21)
    surfGrad1X*, surfGrad1Y*, surfGrad1Z*: seq[T]
    surfDelta*: seq[T]
    marPi*: seq[SymMat3[T]]
    marDvX*, marDvY*, marDvZ*: seq[T]
    thermVol0*: seq[T]
    # Lazily reserved Slice 22 Interfacial CSS & Darcy-Brinkman scratch
    cssVol*: seq[T]
    darcyAlpha*: seq[T]
    # Lazily reserved Slice 25 Anisotropic SPD Darcy-Brinkman tensor scratch
    darcyAlphaTensor*: seq[SymMat3[T]]
    # Lazily reserved Slice 23 TL-CSS Wetting & Static-Boundary Morton scratch
    wallGradX*, wallGradY*, wallGradZ*: seq[T]
    wallWSum*: seq[T]
    tlForceX*, tlForceY*, tlForceZ*: seq[T]
    sbMortonEntries*: seq[tuple[key: uint64, idx: int32]]
    sbMortonRadixScratch*: seq[tuple[key: uint64, idx: int32]]
    sbMortonTmpPos*: seq[Vec3[T]]
    sbMortonTmpPsi*: seq[T]
    sbMortonTmpTemp*: seq[T]
    sbMortonTmpCond*: seq[T]
    sbMortonTmpRobinH*: seq[T]
    sbMortonTmpImposedFlux*: seq[T]
    sbMortonTmpNormal*: seq[Vec3[T]]
    # Lazily reserved Slice 24 kernel-weighted dynamic wall velocity (dynamic wetting)
    wallVelX*, wallVelY*, wallVelZ*: seq[T]
    # Lazily reserved Slice 31 species-diffusion PCG & cavitation / NCG Morton scratch
    specB*, specDiag*, specX*, specR*, specZ*, specP*, specAp*: seq[T]
    mortonTmpGasFrac*, mortonTmpBubbleR*, mortonTmpBubbleRDot*: seq[T]
    mortonTmpBubbleR0*, mortonTmpBubblePGas0*, mortonTmpCavAcImpulse*, mortonTmpCavEAvail*: seq[T]
    # Lazily reserved Slice 33 cavitation acoustic telemetry Morton scratch
    mortonTmpCavAcImpulseSigned*, mortonTmpCavEAcoustic*, mortonTmpCavSPeak*, mortonTmpCavTPeakRel*: seq[T]
    # Lazily reserved Slice 32 soot / particle-cloud / combustion Morton scratch
    mortonTmpSootFv*, mortonTmpPartFv*, mortonTmpFuelFrac*, mortonTmpOxFrac*, mortonTmpCombHeatJ*: seq[T]
    # Lazily reserved Slice 34 2-step combustion Morton scratch & Talbot thermophoresis buffers
    mortonTmpCoFrac*, mortonTmpCo2Frac*, mortonTmpH2oFrac*: seq[T]
    sbMortonTmpFoulVol*: seq[T]
    thPhiBuf*, thFvNextBuf*: seq[T]
    # Lazily reserved Slice 35 burn-off & Secondary Bjerknes buffers
    burnWallWsum*, burnWallYO2*, burnWallRho*, burnWallMO2Avail*: seq[float64]
    burnWallDmReq*, burnWallNuO2*, burnWallNuCo*, burnWallNuCo2*, burnWallDhOx*: seq[float64]
    burnFluidPhi*: seq[float64]
    # Lazily reserved Slice 36 wall-cake spallation buffers
    spallWallWsum*, spallWallTau*, spallWallTg*, spallWallDvSoot*, spallWallDvPart*: seq[float64]
    spallFluidPhi*: seq[float64]
    # Lazily reserved Slice 37 flake transport & Morton scratch
    mortonTmpPartFvBins*: seq[array[MaxFlakeSizeBins, T]]
    flakeVpmX*, flakeVpmY*, flakeVpmZ*, flakeScale*, flakeWallDepI*, flakeNewAlpha*: seq[float64]
    # Lazily reserved Slice 38 flake PBE & Shields bed resuspension scratch
    pbeNewBins*: seq[array[MaxFlakeSizeBins, T]]
    bedReqBins*: seq[array[MaxFlakeSizeBins, float64]]
    bedFluidWsum*, bedFluidTauWsum*: seq[float64]
    bedFluidReqSum*, bedFluidScale*: seq[float64]
    sbMortonTmpBedVolBins*: seq[array[MaxFlakeSizeBins, T]]
    bjForceBuf*: seq[Vec3[T]]
    bjDpRadBuf*: seq[T]
    mortonTmpCavVdotMean*, mortonTmpCavSMeanPrev*: seq[T]

  PbfFluidSystem*[T: SomeFloat] = object
    cfg*: PbfConfig[T]
    kernel*: FluidKernel[T]
    particleMass*: T
    invParticleMass*: T
    pos*, vel*: seq[Vec3[T]]
    staticBoundaryPos*: seq[Vec3[T]]
    staticBoundaryPsi*: seq[T]
    fluidGrid*: FluidHashGrid[T]
    staticGrid*: FluidHashGrid[T]
    staticGridDirty*: bool
    scratch*: PbfScratch[T]
    particleIds*: seq[int32]  ## Optional; permuted alongside pos/vel if len == pos.len
    stepCounter*: int         ## Incremented once per top-level step
    isMultiphase*: bool       ## Default: false (zero-overhead single-phase fast path)
    phases*: seq[FluidPhaseDef[T]]
    cohesionMatrix*: seq[T]   ## Flattened P x P symmetric matrix gamma[p * P + q]
    interfacialTensionMatrix*: seq[InterfacialTensionPairDef[T]] ## Flattened P x P symmetric matrix (diagonal ignored)
    phaseId*: seq[uint16]     ## Per-particle phase index (len == pos.len when isMultiphase)
    pMass*: seq[T]            ## Per-particle mass m_i = rho_{0,p} * sp^3
    pInvMass*: seq[T]         ## Per-particle inverse mass w_i = 1 / m_i
    lastSubsteps*: int        ## Number of substeps executed in most recent step/stepParallel
    lastRheologyIters*: int   ## PCG iterations executed in most recent substep
    # Lazily allocated thermal & phase-change fields (Slice 20 / Slice 29)
    temp*, enthalpy*, liquidFrac*, vaporFrac*: seq[T]
    staticBoundaryTemp*: seq[T]
    staticBoundaryConductivity*: T
    lastThermalIters*: int
    lastThermalPicardIters*: int
    # Slice 23: Triple-line wetting (TL-CSS) & heterogeneous static thermal walls
    wetting*: WettingModel[T]
    interfacialWettingAngles*: seq[T]  ## Flattened P x P matrix (default PI/2); [p*P+q] = theta, [q*P+p] = PI - theta
    hasInterfacialWetting*: bool
    staticBoundaryConductivityPerParticle*: seq[T]
    staticBoundaryRobinH*: seq[T]
    staticBoundaryImposedFlux*: seq[T]
    staticBoundaryNormal*: seq[Vec3[T]]
    xiWallFlux*: T
    xiWallFluxIso*: T
    # Slice 31: lazily allocated NCG species & cavitation bubble state (len == 0 when disabled)
    gasFrac*: seq[T]
    bubbleR*, bubbleRDot*, bubbleR0*, bubblePGas0*: seq[T]
    cavAcImpulse*, cavEAvail*: seq[T]
    # Slice 33: lazily allocated per-particle cavitation acoustic telemetry (len == 0 when disabled)
    cavAcImpulseSigned*, cavEAcoustic*, cavSPeak*, cavTPeakRel*: seq[T]
    lastSpeciesIters*: int
    # Slice 32: lazily allocated soot, particle-cloud, and combustion state (len == 0 when disabled)
    sootFv*, partFv*, fuelFrac*, oxFrac*, combHeatJ*: seq[T]
    # Slice 37: lazily allocated polydisperse flake size-bin volume fractions (len == 0 when nBins <= 1)
    partFvBins*: seq[array[MaxFlakeSizeBins, T]]
    # Lazily allocated Slice 34 2-step combustion species & cold-wall soot fouling volume
    coFrac*, co2Frac*, h2oFrac*: seq[T]
    sbFoulVol*: seq[T]
    # Slice 38: lazily allocated per-boundary per-bin settled bed solid volume (len == 0 when bed resuspension disabled)
    sbBedVolBins*: seq[array[MaxFlakeSizeBins, T]]
    # Lazily allocated Slice 35 Secondary Bjerknes per-particle mean volume-rate & acoustic source
    cavVdotMean*, cavSMeanPrev*: seq[T]

func defaultPbfConfig*[T: SomeFloat](particleSpacing: T = T(0.05)): PbfConfig[T] =
  let eps = when T is float32: T(1e-6) else: T(1e-12)
  PbfConfig[T](
    restDensity: T(1000.0),
    particleSpacing: particleSpacing,
    supportScale: T(2.1),
    kernelKind: fkWendlandC2,
    solverMode: psmJacobi,
    substeps: 2,
    iterations: 6,
    jacobiOmega: T(0.50),
    compliance: T(0.0),
    relaxationEps: eps,
    xsphViscosity: T(0.02),
    vorticityEps: T(0.01),
    gravity: vec3(T(0), T(-9.81), T(0)),
    enableDomainClamp: false,
    domainMin: vec3(T(-1e6), T(-1e6), T(-1e6)),
    domainMax: vec3(T(1e6), T(1e6), T(1e6)),
    mortonSortInterval: 0,
    useSlabSimd: true,
    slabMaxPerParticle: 96'i32,
    enableCfl: false,
    cflFactor: T(0.45),
    cflMinSubsteps: 1,
    cflMaxSubsteps: 16,
    cflMode: pcmFrameLevel,
    rheology: defaultRheology[T](),
    rheologyMaxIters: 40,
    rheologyTol: when T is float32: T(1e-5) else: T(1e-9),
    granular: defaultGranularFriction[T](),
    thermal: defaultThermalPhase[T](),
    thermalVisc: defaultThermalVisc[T](),
    thermalMaxIters: 60,
    thermalTol: when T is float32: T(1e-6) else: T(1e-12),
    thermalPicardIters: 6,
    buoyancy: defaultThermalBuoyancy[T](),
    marangoni: defaultMarangoni[T](),
    thermalSurfaceBc: defaultThermalSurfaceBc[T](),
    darcy: defaultDarcyPorous[T](),
    multiPhysicsCfl: defaultMultiPhysicsCfl[T](),
    participatingMedia: defaultParticipatingMedia[T](),
    boiling: defaultNukiyamaBoiling[T](),
    vaporPlume: defaultVaporPlume[T](),
    vaporOptical: defaultVaporOptical[T](),
    ncg: defaultNcgWaterAir[T](),
    cavitation: defaultCavitationWater[T](),
    sootOptical: defaultSootOptical[T](),
    particleCloud: defaultParticleCloudOptical[T](),
    twoStepComb: defaultTwoStepCombustion[T](),
    sootThermophoresis: defaultSootThermophoresis[T](),
    wallSootThermal: defaultSootFoulingThermal[T](),
    wallSootOxidation: defaultWallSootOxidation[T](),
    bubbleCloudAcoustics: defaultBubbleCloudWater[T](),
    bjerknes: defaultBjerknesWater[T](),
    wallSootSpallation: defaultWallSootSpallation[T](),
  )

func nextPow2Fluid(x: int): int {.inline.} =
  var p = 64
  while p < x:
    p = p shl 1
  p

func hashCellPow2(ix, iy, iz: int32; mask: uint32): int {.inline.} =
  let h = (uint32(ix) * 73856093'u32) xor
          (uint32(iy) * 19349663'u32) xor
          (uint32(iz) * 83492791'u32)
  int(h and mask)

proc initFluidHashGrid*[T: SomeFloat](h: T; expectedPts: int = 256): FluidHashGrid[T] =
  assert h > T(0), "FluidHashGrid cell size h must be positive"
  let tSize = nextPow2Fluid(max(512, expectedPts * 2))
  let cap = max(1, expectedPts)
  FluidHashGrid[T](
    invH: T(1) / h,
    tableSize: tSize,
    mask: uint32(tSize - 1),
    cellStarts: newSeq[int32](tSize + 1),
    entries: newSeq[int32](cap),
    cellIdx: newSeq[int32](cap),
    posX: newSeq[T](cap),
    posY: newSeq[T](cap),
    posZ: newSeq[T](cap),
  )

proc rebuildFluidGrid*[T: SomeFloat](g: var FluidHashGrid[T]; pts: openArray[Vec3[T]]) =
  ## Rebuilds the counting-sort spatial hash grid in O(N) with zero steady-state allocations.
  let n = pts.len
  if g.entries.len < n:
    g.entries.setLen(n)
    g.cellIdx.setLen(n)
  let tSize = g.tableSize
  let mask = g.mask
  let invH = g.invH

  for i in 0 .. tSize:
    g.cellStarts[i] = 0'i32

  for i in 0 ..< n:
    let hc = hashCellPow2(
      int32(floor(pts[i].x * invH)),
      int32(floor(pts[i].y * invH)),
      int32(floor(pts[i].z * invH)),
      mask,
    )
    g.cellIdx[i] = int32(hc)
    inc g.cellStarts[hc]

  var sum = 0'i32
  for i in 0 ..< tSize:
    let c = g.cellStarts[i]
    g.cellStarts[i] = sum
    sum += c
  g.cellStarts[tSize] = sum

  for i in 0 ..< n:
    let hc = int(g.cellIdx[i])
    let p = int(g.cellStarts[hc])
    g.entries[p] = int32(i)
    inc g.cellStarts[hc]

  for i in countdown(tSize, 1):
    g.cellStarts[i] = g.cellStarts[i - 1]
  g.cellStarts[0] = 0'i32

proc rebuildFluidGridSoa*[T: SomeFloat](g: var FluidHashGrid[T]; px, py, pz: openArray[T]) =
  ## Rebuilds the counting-sort spatial hash grid in O(N) and packs bucket-contiguous
  ## SoA coordinates (`posX`, `posY`, `posZ`) for 4-wide `Simd4` slab neighbor queries.
  ## Preserves identical `cellStarts` and `entries` layout to `rebuildFluidGrid`.
  let n = px.len
  if g.entries.len < n:
    g.entries.setLen(n)
    g.cellIdx.setLen(n)
  if g.posX.len < n:
    g.posX.setLen(n)
    g.posY.setLen(n)
    g.posZ.setLen(n)
  let tSize = g.tableSize
  let mask = g.mask
  let invH = g.invH

  for b in 0 .. tSize:
    g.cellStarts[b] = 0'i32

  for i in 0 ..< n:
    let hc = hashCellPow2(
      int32(floor(px[i] * invH)),
      int32(floor(py[i] * invH)),
      int32(floor(pz[i] * invH)),
      mask,
    )
    g.cellIdx[i] = int32(hc)
    inc g.cellStarts[hc]

  var sum = 0'i32
  for b in 0 ..< tSize:
    let c = g.cellStarts[b]
    g.cellStarts[b] = sum
    sum += c
  g.cellStarts[tSize] = sum

  for i in 0 ..< n:
    let b = int(g.cellIdx[i])
    let dst = int(g.cellStarts[b])
    g.entries[dst] = int32(i)
    g.posX[dst] = px[i]
    g.posY[dst] = py[i]
    g.posZ[dst] = pz[i]
    g.cellStarts[b] = int32(dst + 1)

  for b in countdown(tSize, 1):
    g.cellStarts[b] = g.cellStarts[b - 1]
  g.cellStarts[0] = 0'i32

# --- Single-Pass ContigSlab + Simd4 Neighbor Search with Deterministic Overflow Fallback ---

proc reserveSlab*(s: var FluidSlabNeighbors; n: int; maxSlab: int32 = 96'i32) =
  let ms = max(1'i32, maxSlab)
  s.maxSlab = ms
  if s.counts.len < n: s.counts.setLen(n)
  if s.ovCounts.len < n: s.ovCounts.setLen(n)
  if s.ovOff.len < n + 1: s.ovOff.setLen(n + 1)
  let slabLen = n * int(ms)
  if s.slab.len < slabLen: s.slab.setLen(slabLen)

type
  SlabQueryCtx[T: SomeFloat] = object
    nQuery: int
    invH, h2: T
    mask: uint32
    excludeSelf: bool
    maxSlab: int32
    qx, qy, qz: ptr UncheckedArray[T]
    cellStarts, entries: ptr UncheckedArray[int32]
    gx, gy, gz: ptr UncheckedArray[T]
    counts, slab, ovCounts, ovOff, ovIdx: ptr UncheckedArray[int32]

proc slabQueryPass1Worker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SlabQueryCtx[T]](rawCtx)
  let invH = c.invH
  let h2 = c.h2
  let mask = c.mask
  let excl = c.excludeSelf
  let maxSlab = c.maxSlab

  var prevIx = low(int32)
  var prevIy = low(int32)
  var prevIz = low(int32)
  var nNonEmpty = 0
  var cachedStarts: array[27, int32]
  var cachedEnds: array[27, int32]

  for i in startIdx ..< endIdx:
    let qxi = c.qx[i]
    let qyi = c.qy[i]
    let qzi = c.qz[i]
    let ix = int32(floor(qxi * invH))
    let iy = int32(floor(qyi * invH))
    let iz = int32(floor(qzi * invH))

    if ix != prevIx or iy != prevIy or iz != prevIz:
      prevIx = ix; prevIy = iy; prevIz = iz
      var seen: array[27, int32]
      var nSeen = 0
      nNonEmpty = 0
      for dz in -1'i32 .. 1'i32:
        for dy in -1'i32 .. 1'i32:
          for dx in -1'i32 .. 1'i32:
            let b = int32(hashCellPow2(ix + dx, iy + dy, iz + dz, mask))
            let bs = c.cellStarts[b]
            let be = c.cellStarts[b + 1]
            if bs == be: continue
            var dup = false
            for s in 0 ..< nSeen:
              if seen[s] == b:
                dup = true; break
            if dup: continue
            seen[nSeen] = b; inc nSeen
            cachedStarts[nNonEmpty] = bs
            cachedEnds[nNonEmpty] = be
            inc nNonEmpty

    let qxv = splat4(qxi)
    let qyv = splat4(qyi)
    let qzv = splat4(qzi)
    let baseOff = i * int(maxSlab)
    var cnt = 0'i32
    var ov = 0'i32
    let i32 = int32(i)

    for bi in 0 ..< nNonEmpty:
      var k = int(cachedStarts[bi])
      let kEnd = int(cachedEnds[bi])
      while k + 4 <= kEnd:
        let dxv = qxv - set4(c.gx[k], c.gx[k+1], c.gx[k+2], c.gx[k+3])
        let dyv = qyv - set4(c.gy[k], c.gy[k+1], c.gy[k+2], c.gy[k+3])
        let dzv = qzv - set4(c.gz[k], c.gz[k+1], c.gz[k+2], c.gz[k+3])
        let d2v = dxv * dxv + dyv * dyv + dzv * dzv
        let d2a = unpack4(d2v)
        for lane in 0 ..< 4:
          if d2a[lane] < h2:
            let j = c.entries[k + lane]
            if (not excl) or (j != i32):
              if cnt < maxSlab:
                c.slab[baseOff + int(cnt)] = j
                inc cnt
              else:
                inc ov
        k += 4
      while k < kEnd:
        let dx = qxi - c.gx[k]
        let dy = qyi - c.gy[k]
        let dz = qzi - c.gz[k]
        if dx * dx + dy * dy + dz * dz < h2:
          let j = c.entries[k]
          if (not excl) or (j != i32):
            if cnt < maxSlab:
              c.slab[baseOff + int(cnt)] = j
              inc cnt
            else:
              inc ov
        inc k

    c.counts[i] = cnt
    c.ovCounts[i] = ov

proc slabQueryOverflowWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SlabQueryCtx[T]](rawCtx)
  let invH = c.invH
  let h2 = c.h2
  let mask = c.mask
  let excl = c.excludeSelf
  let maxSlab = c.maxSlab
  for i in startIdx ..< endIdx:
    if c.ovCounts[i] == 0'i32: continue
    let qxi = c.qx[i]; let qyi = c.qy[i]; let qzi = c.qz[i]
    let ix = int32(floor(qxi * invH))
    let iy = int32(floor(qyi * invH))
    let iz = int32(floor(qzi * invH))
    var seen: array[27, int32]
    var nSeen = 0
    var seenValid = 0'i32
    var writePos = int(c.ovOff[i])
    let i32 = int32(i)
    for dz in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dx in -1'i32 .. 1'i32:
          let b = int32(hashCellPow2(ix + dx, iy + dy, iz + dz, mask))
          let bs = c.cellStarts[b]
          let be = c.cellStarts[b + 1]
          if bs == be: continue
          var dup = false
          for s in 0 ..< nSeen:
            if seen[s] == b: dup = true; break
          if dup: continue
          seen[nSeen] = b; inc nSeen
          for k in int(bs) ..< int(be):
            let ddx = qxi - c.gx[k]
            let ddy = qyi - c.gy[k]
            let ddz = qzi - c.gz[k]
            if ddx * ddx + ddy * ddy + ddz * ddz < h2:
              let j = c.entries[k]
              if (not excl) or (j != i32):
                if seenValid >= maxSlab:
                  c.ovIdx[writePos] = j
                  inc writePos
                inc seenValid

proc queryFluidNeighborsSlabImpl[T: SomeFloat](
  g: FluidHashGrid[T];
  qx, qy, qz: openArray[T];
  h: T;
  excludeSelf: bool;
  s: var FluidSlabNeighbors;
  poolPtr: ptr ForkJoinPool;
) =
  let nq = qx.len
  s.hasOverflow = false
  s.active = true
  if nq == 0:
    return
  let ms = if s.maxSlab > 0'i32: s.maxSlab else: 96'i32
  s.reserveSlab(nq, ms)
  if g.cellStarts[g.tableSize] == 0'i32:
    for i in 0 ..< nq:
      s.counts[i] = 0'i32
      s.ovCounts[i] = 0'i32
      s.ovOff[i] = 0'i32
    s.ovOff[nq] = 0'i32
    return
  var ctx = SlabQueryCtx[T](
    nQuery: nq, invH: g.invH, h2: h * h, mask: g.mask,
    excludeSelf: excludeSelf, maxSlab: s.maxSlab,
    qx: cast[ptr UncheckedArray[T]](unsafeAddr qx[0]),
    qy: cast[ptr UncheckedArray[T]](unsafeAddr qy[0]),
    qz: cast[ptr UncheckedArray[T]](unsafeAddr qz[0]),
    cellStarts: cast[ptr UncheckedArray[int32]](unsafeAddr g.cellStarts[0]),
    entries: cast[ptr UncheckedArray[int32]](unsafeAddr g.entries[0]),
    gx: cast[ptr UncheckedArray[T]](unsafeAddr g.posX[0]),
    gy: cast[ptr UncheckedArray[T]](unsafeAddr g.posY[0]),
    gz: cast[ptr UncheckedArray[T]](unsafeAddr g.posZ[0]),
    counts: cast[ptr UncheckedArray[int32]](addr s.counts[0]),
    slab: cast[ptr UncheckedArray[int32]](addr s.slab[0]),
    ovCounts: cast[ptr UncheckedArray[int32]](addr s.ovCounts[0]),
    ovOff: cast[ptr UncheckedArray[int32]](addr s.ovOff[0]),
    ovIdx: nil,
  )
  if poolPtr != nil:
    poolPtr[].parallelFor(nq, 64, slabQueryPass1Worker[T], addr ctx)
  else:
    slabQueryPass1Worker[T](0, nq, addr ctx)

  var totalOv = 0'i32
  for i in 0 ..< nq:
    s.ovOff[i] = totalOv
    totalOv += s.ovCounts[i]
  s.ovOff[nq] = totalOv
  if totalOv > 0'i32:
    s.hasOverflow = true
    if s.ovIdx.len < int(totalOv):
      s.ovIdx.setLen(max(int(totalOv), max(256, s.ovIdx.len * 2)))
    ctx.ovIdx = cast[ptr UncheckedArray[int32]](addr s.ovIdx[0])
    if poolPtr != nil:
      poolPtr[].parallelFor(nq, 64, slabQueryOverflowWorker[T], addr ctx)
    else:
      slabQueryOverflowWorker[T](0, nq, addr ctx)

proc queryFluidNeighborsSlab*[T: SomeFloat](
  g: FluidHashGrid[T];
  qx, qy, qz: openArray[T];
  h: T;
  excludeSelf: bool;
  s: var FluidSlabNeighbors;
) =
  ## Serial single-pass ContigSlab neighbor query (bitwise-identical to `queryFluidNeighborsSlabParallel`).
  queryFluidNeighborsSlabImpl(g, qx, qy, qz, h, excludeSelf, s, nil)

proc queryFluidNeighborsSlabParallel*[T: SomeFloat](
  g: FluidHashGrid[T];
  qx, qy, qz: openArray[T];
  h: T;
  excludeSelf: bool;
  s: var FluidSlabNeighbors;
  pool: var ForkJoinPool;
) =
  ## Parallel single-pass ContigSlab neighbor query (bitwise-identical across `T = 1..8` and serial).
  queryFluidNeighborsSlabImpl(g, qx, qy, qz, h, excludeSelf, s, addr pool)

iterator fluidNeighbors*[T: SomeFloat](f: PbfFluidSystem[T]; i: int): int32 =
  ## Unified iterator over fluid-fluid neighbor indices of particle `i` from the most
  ## recent substep (works identically whether `useSlabSimd` or legacy CSR ran).
  if f.scratch.ffSlab.active:
    let baseOff = i * int(f.scratch.ffSlab.maxSlab)
    let cnt = int(f.scratch.ffSlab.counts[i])
    for k in 0 ..< cnt:
      yield f.scratch.ffSlab.slab[baseOff + k]
    if f.scratch.ffSlab.hasOverflow:
      for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]):
        yield f.scratch.ffSlab.ovIdx[e]
  else:
    for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
      yield f.scratch.ffIdx[k]

# --- Thread-Safe 2-Pass Parallel CSR Neighbor Search (Trap #1, Legacy & Coupling Path) ---

type
  CsrQueryCtx[T: SomeFloat] = object
    nQuery: int
    h2, invH: T
    mask: uint32
    excludeSelf: bool
    qPts, sPts: ptr UncheckedArray[Vec3[T]]
    cellStarts, entries: ptr UncheckedArray[int32]
    counts, offsets, indices: ptr UncheckedArray[int32]

proc csrCountWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CsrQueryCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let p = c.qPts[i]
    let cx = int32(floor(p.x * c.invH))
    let cy = int32(floor(p.y * c.invH))
    let cz = int32(floor(p.z * c.invH))
    var buckets: array[27, int32]
    var nb = 0
    var cnt = 0'i32
    for dz in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dx in -1'i32 .. 1'i32:
          let hc = int32(hashCellPow2(cx + dx, cy + dy, cz + dz, c.mask))
          var dup = false
          for u in 0 ..< nb:
            if buckets[u] == hc:
              dup = true
              break
          if dup:
            continue
          buckets[nb] = hc
          inc nb
          for k in int(c.cellStarts[hc]) ..< int(c.cellStarts[hc + 1]):
            let j = c.entries[k]
            if c.excludeSelf and int(j) == i:
              continue
            if lengthSq(p - c.sPts[j]) < c.h2:
              inc cnt
    c.counts[i] = cnt

proc csrFillWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CsrQueryCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let p = c.qPts[i]
    let cx = int32(floor(p.x * c.invH))
    let cy = int32(floor(p.y * c.invH))
    let cz = int32(floor(p.z * c.invH))
    var buckets: array[27, int32]
    var nb = 0
    var dst = int(c.offsets[i])
    for dz in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dx in -1'i32 .. 1'i32:
          let hc = int32(hashCellPow2(cx + dx, cy + dy, cz + dz, c.mask))
          var dup = false
          for u in 0 ..< nb:
            if buckets[u] == hc:
              dup = true
              break
          if dup:
            continue
          buckets[nb] = hc
          inc nb
          for k in int(c.cellStarts[hc]) ..< int(c.cellStarts[hc + 1]):
            let j = c.entries[k]
            if c.excludeSelf and int(j) == i:
              continue
            if lengthSq(p - c.sPts[j]) < c.h2:
              c.indices[dst] = j
              inc dst

proc queryFluidNeighbors*[T: SomeFloat](
  g: FluidHashGrid[T];
  qPts, sPts: openArray[Vec3[T]];
  h: T;
  excludeSelf: bool;
  counts, offsets, indices: var seq[int32];
) =
  ## Serial 2-pass CSR neighbor query (bitwise-identical to `queryFluidNeighborsParallel`).
  let nq = qPts.len
  if counts.len < nq: counts.setLen(nq)
  if offsets.len != nq + 1: offsets.setLen(nq + 1)
  if nq == 0 or sPts.len == 0:
    for i in 0 .. nq:
      offsets[i] = 0'i32
    return
  var ctx = CsrQueryCtx[T](
    nQuery: nq,
    h2: h * h,
    invH: g.invH,
    mask: g.mask,
    excludeSelf: excludeSelf,
    qPts: cast[ptr UncheckedArray[Vec3[T]]](unsafeAddr qPts[0]),
    sPts: cast[ptr UncheckedArray[Vec3[T]]](unsafeAddr sPts[0]),
    cellStarts: cast[ptr UncheckedArray[int32]](unsafeAddr g.cellStarts[0]),
    entries: cast[ptr UncheckedArray[int32]](unsafeAddr g.entries[0]),
    counts: cast[ptr UncheckedArray[int32]](addr counts[0]),
    offsets: cast[ptr UncheckedArray[int32]](addr offsets[0]),
    indices: nil,
  )
  csrCountWorker[T](0, nq, addr ctx)
  var total = 0'i32
  for i in 0 ..< nq:
    offsets[i] = total
    total += counts[i]
  offsets[nq] = total
  if indices.len < int(total):
    indices.setLen(int(total))
  if total > 0:
    ctx.indices = cast[ptr UncheckedArray[int32]](addr indices[0])
    csrFillWorker[T](0, nq, addr ctx)

proc queryFluidNeighborsParallel*[T: SomeFloat](
  g: FluidHashGrid[T];
  qPts, sPts: openArray[Vec3[T]];
  h: T;
  excludeSelf: bool;
  counts, offsets, indices: var seq[int32];
  pool: var ForkJoinPool;
) =
  ## Parallel 2-pass CSR neighbor query (bitwise-identical across `T = 1..8` and serial).
  let nq = qPts.len
  if counts.len < nq: counts.setLen(nq)
  if offsets.len != nq + 1: offsets.setLen(nq + 1)
  if nq == 0 or sPts.len == 0:
    for i in 0 .. nq:
      offsets[i] = 0'i32
    return
  var ctx = CsrQueryCtx[T](
    nQuery: nq,
    h2: h * h,
    invH: g.invH,
    mask: g.mask,
    excludeSelf: excludeSelf,
    qPts: cast[ptr UncheckedArray[Vec3[T]]](unsafeAddr qPts[0]),
    sPts: cast[ptr UncheckedArray[Vec3[T]]](unsafeAddr sPts[0]),
    cellStarts: cast[ptr UncheckedArray[int32]](unsafeAddr g.cellStarts[0]),
    entries: cast[ptr UncheckedArray[int32]](unsafeAddr g.entries[0]),
    counts: cast[ptr UncheckedArray[int32]](addr counts[0]),
    offsets: cast[ptr UncheckedArray[int32]](addr offsets[0]),
    indices: nil,
  )
  pool.parallelFor(nq, 64, csrCountWorker[T], addr ctx)
  var total = 0'i32
  for i in 0 ..< nq:
    offsets[i] = total
    total += counts[i]
  offsets[nq] = total
  if indices.len < int(total):
    indices.setLen(int(total))
  if total > 0:
    ctx.indices = cast[ptr UncheckedArray[int32]](addr indices[0])
    pool.parallelFor(nq, 64, csrFillWorker[T], addr ctx)

# --- PbfFluidSystem Setup & Scratch Management ---

proc ensureFluidScratch*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let nf = f.pos.len
  if f.scratch.pred.len < nf: f.scratch.pred.setLen(nf)
  if f.scratch.dp.len < nf: f.scratch.dp.setLen(nf)
  if f.scratch.vort.len < nf: f.scratch.vort.setLen(nf)
  if f.scratch.lam.len < nf: f.scratch.lam.setLen(nf)
  if f.scratch.dLam.len < nf: f.scratch.dLam.setLen(nf)
  if f.scratch.rho.len < nf: f.scratch.rho.setLen(nf)
  if f.scratch.vortMag.len < nf: f.scratch.vortMag.setLen(nf)
  if f.scratch.ffCounts.len < nf: f.scratch.ffCounts.setLen(nf)
  if f.scratch.ffOff.len != nf + 1: f.scratch.ffOff.setLen(nf + 1)
  if f.scratch.sbCounts.len < nf: f.scratch.sbCounts.setLen(nf)
  if f.scratch.sbOff.len != nf + 1: f.scratch.sbOff.setLen(nf + 1)
  if f.scratch.dbCounts.len < nf: f.scratch.dbCounts.setLen(nf)
  if f.scratch.dbOff.len != nf + 1: f.scratch.dbOff.setLen(nf + 1)
  if f.scratch.predX.len < nf:
    f.scratch.predX.setLen(nf); f.scratch.predY.setLen(nf); f.scratch.predZ.setLen(nf)
  if f.scratch.velX.len < nf:
    f.scratch.velX.setLen(nf); f.scratch.velY.setLen(nf); f.scratch.velZ.setLen(nf)
  if f.scratch.dpX.len < nf:
    f.scratch.dpX.setLen(nf); f.scratch.dpY.setLen(nf); f.scratch.dpZ.setLen(nf)
  if f.scratch.vortX.len < nf:
    f.scratch.vortX.setLen(nf); f.scratch.vortY.setLen(nf); f.scratch.vortZ.setLen(nf)
  let ms = max(1'i32, f.cfg.slabMaxPerParticle)
  if f.cfg.useSlabSimd:
    f.scratch.ffSlab.reserveSlab(nf, ms)
    f.scratch.sbSlab.reserveSlab(nf, ms)

proc hasActiveThermalSurfaceBc*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true if free-surface thermal BCs (Robin / Stefan-Boltzmann / flux) are enabled.
  if f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].thermalSurfaceBc.enabled:
        return true
    return false
  f.cfg.thermalSurfaceBc.enabled

proc hasActiveP1Diffusion*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Slice 28: true if optically-thick P1/Rosseland fluid-fluid radiative diffusion is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if hasParticipatingP1(f.phases[p].participatingMedia):
        return true
  hasParticipatingP1(f.cfg.participatingMedia)

proc hasActiveRadiation*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true if Stefan-Boltzmann surface radiation (emissivity > 0) is enabled,
  ## or (Slice 28) if P1/Rosseland participating-media fluid diffusion is enabled.
  if f.hasActiveP1Diffusion():
    return true
  if f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].thermalSurfaceBc.enabled and f.phases[p].thermalSurfaceBc.emissivity > T(0):
        return true
    return false
  f.cfg.thermalSurfaceBc.enabled and f.cfg.thermalSurfaceBc.emissivity > T(0)

proc hasActiveBuoyancy*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true if Boussinesq or thermal-expansion buoyancy is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].buoyancy.kind != tbkNone and f.phases[p].buoyancy.beta != T(0):
        return true
    return false
  f.cfg.buoyancy.kind != tbkNone and f.cfg.buoyancy.beta != T(0)

proc hasActiveBoussinesq*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true if Boussinesq buoyancy is enabled for single-phase or any phase.
  if f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].buoyancy.kind == tbkBoussinesq and f.phases[p].buoyancy.beta != T(0):
        return true
    return false
  f.cfg.buoyancy.kind == tbkBoussinesq and f.cfg.buoyancy.beta != T(0)

proc hasActiveThermalExpansion*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true if non-Boussinesq variable rest-volume thermal expansion is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].buoyancy.kind == tbkThermalExpansion and f.phases[p].buoyancy.beta != T(0):
        return true
    return false
  f.cfg.buoyancy.kind == tbkThermalExpansion and f.cfg.buoyancy.beta != T(0)

proc hasActiveMarangoni*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true if Conservative CSS Marangoni thermocapillary stress is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].marangoni.kind != mkNone and f.phases[p].marangoni.sigmaT != T(0):
        return true
    return false
  f.cfg.marangoni.kind != mkNone and f.cfg.marangoni.sigmaT != T(0)

proc hasActiveInterfacialTension*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true when any off-diagonal pair (p != q) has non-zero sigma0 or sigmaT.
  if not f.isMultiphase or f.phases.len < 2:
    return false
  let nP = f.phases.len
  if f.interfacialTensionMatrix.len != nP * nP:
    return false
  for p in 0 ..< nP:
    for q in 0 ..< nP:
      if p != q:
        let pair = f.interfacialTensionMatrix[p * nP + q]
        if pair.sigma0 != T(0) or pair.sigmaT != T(0):
          return true
  false

proc hasActiveThermal*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true if thermal conduction, phase-change, or surface thermal BCs are enabled.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].thermal.enabled or f.phases[i].thermalSurfaceBc.enabled:
        return true
    return false
  f.cfg.thermal.enabled or f.cfg.thermalSurfaceBc.enabled

proc hasActiveWetting*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true if single-phase, per-phase, or multi-phase interfacial TL-CSS wetting is active.
  if f.hasInterfacialWetting and f.isMultiphase and f.phases.len >= 2:
    return true
  if f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].wetting.enabled and f.phases[p].wetting.sigma0 > T(0):
        return true
  f.wetting.enabled and f.wetting.sigma0 > T(0)

proc ensureSurfaceScratch*[T: SomeFloat](f: var PbfFluidSystem[T]; n: int) =
  ## Lazily reserves surface unity-gradient, CSS Marangoni, TL-CSS wetting, and thermal-expansion scratch buffers.
  let c = max(16, n)
  if f.scratch.surfGrad1X.len < c:
    f.scratch.surfGrad1X.setLen(c)
    f.scratch.surfGrad1Y.setLen(c)
    f.scratch.surfGrad1Z.setLen(c)
    f.scratch.surfDelta.setLen(c)
    f.scratch.marPi.setLen(c)
    f.scratch.marDvX.setLen(c)
    f.scratch.marDvY.setLen(c)
    f.scratch.marDvZ.setLen(c)
    f.scratch.thermVol0.setLen(c)
  if f.scratch.cssVol.len < c:
    f.scratch.cssVol.setLen(c)
  if f.scratch.wallGradX.len < c:
    f.scratch.wallGradX.setLen(c)
    f.scratch.wallGradY.setLen(c)
    f.scratch.wallGradZ.setLen(c)
    f.scratch.wallWSum.setLen(c)
    f.scratch.tlForceX.setLen(c)
    f.scratch.tlForceY.setLen(c)
    f.scratch.tlForceZ.setLen(c)

proc hasActiveDynamicWetting*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Slice 24: true if any active wetting model has velocity-dependent (hysteresis / Cox-Voinov) dynamics.
  if f.wetting.enabled and f.wetting.sigma0 > T(0) and hasVelocityDependentWetting(f.wetting):
    return true
  if f.isMultiphase:
    for p in 0 ..< f.phases.len:
      if f.phases[p].wetting.enabled and f.phases[p].wetting.sigma0 > T(0) and hasVelocityDependentWetting(f.phases[p].wetting):
        return true
  false

proc hasActiveThermalVisc*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].thermalVisc.kind != tvkNone:
        return true
    return false
  f.cfg.thermalVisc.kind != tvkNone

proc hasActiveRheology*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true when any active single-phase or multiphase rheology or thermal viscosity is configured.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].rheology.kind != rkNone or f.phases[i].thermalVisc.kind != tvkNone:
        return true
    return false
  f.cfg.rheology.kind != rkNone or f.cfg.thermalVisc.kind != tvkNone

proc hasActiveDarcy*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true when any single-phase or multiphase Carman-Kozeny / porous Darcy drag is active.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].darcy.kind != dpkNone:
        return true
    return false
  f.cfg.darcy.kind != dpkNone

proc hasActiveBoiling*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Slice 29: true when 3-phase vaporization or Nukiyama wall boiling is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if hasBoilingPhase(f.phases[i].thermal) or f.phases[i].boiling.enabled:
        return true
    return false
  hasBoilingPhase(f.cfg.thermal) or f.cfg.boiling.enabled

proc hasActiveVaporPlume*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Slice 29: true when void-fraction vapor buoyancy or semi-implicit drift drag is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      let vp = f.phases[i].vaporPlume
      if vp.buoyancyKind != vbkNone or vp.enableDrag or vp.enablePairwiseDrag:
        return true
    return false
  let vp = f.cfg.vaporPlume
  vp.buoyancyKind != vbkNone or vp.enableDrag or vp.enablePairwiseDrag

proc hasActiveCondensation*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Slice 29: true when symmetric Ranz-Marshall subcooled bulk condensation is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].vaporPlume.enableCondensation:
        return true
    return false
  f.cfg.vaporPlume.enableCondensation

proc hasActiveVaporOptical*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Slice 29: true when vapor-fraction optical attenuation / flux-limited P1 is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].vaporOptical.enabled:
        return true
    return false
  f.cfg.vaporOptical.enabled

proc hasAnyVaporState[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  f.hasActiveBoiling() or f.hasActiveVaporPlume() or f.hasActiveCondensation() or f.hasActiveVaporOptical()

proc hasActiveAnisoDarcy*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true when any single-phase or multiphase anisotropic SPD porous tensor is active.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].darcy.kind == dpkAnisotropicPorous:
        return true
    return false
  f.cfg.darcy.kind == dpkAnisotropicPorous

proc hasActiveImplicitVelocitySolve*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Returns true when either implicit viscosity/rheology or Darcy porous drag is active.
  f.hasActiveRheology() or f.hasActiveDarcy()

proc ensureDarcyScratch*[T: SomeFloat](f: var PbfFluidSystem[T]; n: int) =
  let c = max(16, n)
  if f.scratch.darcyAlpha.len < c:
    f.scratch.darcyAlpha.setLen(c)
  if f.hasActiveAnisoDarcy() and f.scratch.darcyAlphaTensor.len < c:
    f.scratch.darcyAlphaTensor.setLen(c)

proc ensureThermalScratch*[T: SomeFloat](f: var PbfFluidSystem[T]; n: int) =
  ## Lazily reserves Cleary-Monaghan dT-PCG & Voller-Prakash enthalpy scratch buffers.
  let c = max(16, n)
  let nc = (c + 63) div 64
  if f.scratch.thermB.len < c:
    f.scratch.thermB.setLen(c)
    f.scratch.thermDiag.setLen(c)
    f.scratch.thermDt.setLen(c)
    f.scratch.thermR.setLen(c)
    f.scratch.thermZ.setLen(c)
    f.scratch.thermP.setLen(c)
    f.scratch.thermAp.setLen(c)
    f.scratch.thermCeFF.setLen(c)
    f.scratch.thermTStar.setLen(c)
    f.scratch.thermH0.setLen(c)
    f.scratch.thermHCur.setLen(c)
  if f.scratch.pcgChunkSums.len < nc:
    f.scratch.pcgChunkSums.setLen(nc)

proc initThermalState*[T: SomeFloat](f: var PbfFluidSystem[T]; defaultTemp: T) =
  ## Initializes per-particle temperature, specific enthalpy, liquid fraction, and (lazily) vapor fraction.
  let n = f.pos.len
  f.temp.setLen(n)
  f.enthalpy.setLen(n)
  f.liquidFrac.setLen(n)
  let useVap = f.hasAnyVaporState()
  if useVap:
    f.vaporFrac.setLen(n)
  for i in 0 ..< n:
    let tp = if f.isMultiphase and f.phaseId.len == n: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
    if hasBoilingPhase(tp):
      let h = enthalpyFromTemp3Phase(tp, defaultTemp, T(0))
      let st = evalEnthalpyState3Phase(tp, h)
      f.temp[i] = st.temp
      f.enthalpy[i] = h
      f.liquidFrac[i] = st.liquidFrac
      if useVap: f.vaporFrac[i] = st.vaporFrac
    else:
      let h = enthalpyFromTemp(tp, defaultTemp)
      let st = evalEnthalpyState(tp, h)
      f.temp[i] = st.temp
      f.enthalpy[i] = h
      f.liquidFrac[i] = st.liquidFrac
      if useVap: f.vaporFrac[i] = T(0)
  f.ensureThermalScratch(n)

proc setParticleTemperature*[T: SomeFloat](f: var PbfFluidSystem[T]; idx: int; temp: T) =
  ## Sets particle `idx` temperature and synchronizes its enthalpy, liquid fraction & vapor fraction.
  let n = f.pos.len
  if f.temp.len != n:
    let tDef = if f.isMultiphase and f.phases.len > 0: f.phases[0].thermal.tRef else: f.cfg.thermal.tRef
    f.initThermalState(tDef)
  let tp = if f.isMultiphase and f.phaseId.len == n: f.phases[int(f.phaseId[idx])].thermal else: f.cfg.thermal
  if hasBoilingPhase(tp):
    let h = enthalpyFromTemp3Phase(tp, temp, T(0))
    let st = evalEnthalpyState3Phase(tp, h)
    f.temp[idx] = st.temp
    f.enthalpy[idx] = h
    f.liquidFrac[idx] = st.liquidFrac
    if f.vaporFrac.len == n: f.vaporFrac[idx] = st.vaporFrac
  else:
    let h = enthalpyFromTemp(tp, temp)
    let st = evalEnthalpyState(tp, h)
    f.temp[idx] = st.temp
    f.enthalpy[idx] = h
    f.liquidFrac[idx] = st.liquidFrac
    if f.vaporFrac.len == n: f.vaporFrac[idx] = T(0)

proc setParticleVaporFrac*[T: SomeFloat](f: var PbfFluidSystem[T]; idx: int; fv: T) =
  ## Slice 29: sets particle `idx` vapor mass fraction f_v in [0, 1] and synchronizes 3-phase enthalpy if active.
  let n = f.pos.len
  if f.vaporFrac.len != n:
    f.vaporFrac.setLen(n)
  let fvClamped = clamp(fv, T(0), T(1))
  f.vaporFrac[idx] = fvClamped
  let tp = if f.isMultiphase and f.phaseId.len == n: f.phases[int(f.phaseId[idx])].thermal else: f.cfg.thermal
  if hasBoilingPhase(tp):
    if f.temp.len != n:
      let tDef = if f.isMultiphase and f.phases.len > 0: f.phases[0].thermal.tRef else: f.cfg.thermal.tRef
      f.initThermalState(tDef)
    let h = enthalpyFromTemp3Phase(tp, tp.tBoilLo, fvClamped)
    let st = evalEnthalpyState3Phase(tp, h)
    f.enthalpy[idx] = h
    f.temp[idx] = st.temp
    f.liquidFrac[idx] = st.liquidFrac
    f.vaporFrac[idx] = st.vaporFrac

proc ensureRheologyScratch*[T: SomeFloat](f: var PbfFluidSystem[T]; n: int) =
  ## Lazily reserves Weiler (2018) PCG scratch buffers for at least `n` fluid particles.
  let c = max(16, n)
  let nc = (c + 63) div 64
  if f.scratch.rheoGdot.len < c:
    f.scratch.rheoGdot.setLen(c)
    f.scratch.rheoMuEff.setLen(c)
    f.scratch.rheoVol.setLen(c)
    f.scratch.rheoDiagInv.setLen(c)
    f.scratch.pcgVx.setLen(c)
    f.scratch.pcgVy.setLen(c)
    f.scratch.pcgVz.setLen(c)
    f.scratch.pcgBx.setLen(c)
    f.scratch.pcgBy.setLen(c)
    f.scratch.pcgBz.setLen(c)
    f.scratch.pcgRx.setLen(c)
    f.scratch.pcgRy.setLen(c)
    f.scratch.pcgRz.setLen(c)
    f.scratch.pcgZx.setLen(c)
    f.scratch.pcgZy.setLen(c)
    f.scratch.pcgZz.setLen(c)
    f.scratch.pcgPx.setLen(c)
    f.scratch.pcgPy.setLen(c)
    f.scratch.pcgPz.setLen(c)
    f.scratch.pcgApx.setLen(c)
    f.scratch.pcgApy.setLen(c)
    f.scratch.pcgApz.setLen(c)
  if f.scratch.pcgChunkSums.len < nc:
    f.scratch.pcgChunkSums.setLen(nc)

proc reserveFluidScratch*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  maxFluid, maxStaticB, maxDynB: int;
) =
  ## Pre-reserves all transient PBF, CSR, and ContigSlab/SoA buffers so steady-state
  ## stepping performs zero heap allocations.
  let nf = max(16, maxFluid)
  let ns = max(16, maxStaticB)
  let nd = max(16, maxDynB)
  let ms = max(1'i32, f.cfg.slabMaxPerParticle)
  f.fluidGrid = initFluidHashGrid[T](f.kernel.h, nf)
  f.staticGrid = initFluidHashGrid[T](f.kernel.h, max(ns, f.staticBoundaryPos.len))
  f.staticGridDirty = true

  f.scratch.pred = newSeq[Vec3[T]](nf)
  f.scratch.dp = newSeq[Vec3[T]](nf)
  f.scratch.vort = newSeq[Vec3[T]](nf)
  f.scratch.lam = newSeq[T](nf)
  f.scratch.dLam = newSeq[T](nf)
  f.scratch.rho = newSeq[T](nf)
  f.scratch.vortMag = newSeq[T](nf)

  f.scratch.ffCounts = newSeq[int32](nf)
  f.scratch.ffOff = newSeq[int32](nf + 1)
  f.scratch.ffIdx = newSeqOfCap[int32](nf * 64)

  f.scratch.sbCounts = newSeq[int32](nf)
  f.scratch.sbOff = newSeq[int32](nf + 1)
  f.scratch.sbIdx = newSeqOfCap[int32](nf * 32)

  f.scratch.dbCounts = newSeq[int32](nf)
  f.scratch.dbOff = newSeq[int32](nf + 1)
  f.scratch.dbIdx = newSeqOfCap[int32](min(nf * 32, nf * nd))

  f.scratch.predX = newSeq[T](nf)
  f.scratch.predY = newSeq[T](nf)
  f.scratch.predZ = newSeq[T](nf)
  f.scratch.velX = newSeq[T](nf)
  f.scratch.velY = newSeq[T](nf)
  f.scratch.velZ = newSeq[T](nf)
  f.scratch.dpX = newSeq[T](nf)
  f.scratch.dpY = newSeq[T](nf)
  f.scratch.dpZ = newSeq[T](nf)
  f.scratch.vortX = newSeq[T](nf)
  f.scratch.vortY = newSeq[T](nf)
  f.scratch.vortZ = newSeq[T](nf)
  let sbCap = max(ns, f.staticBoundaryPos.len)
  f.scratch.sbPosX = newSeq[T](sbCap)
  f.scratch.sbPosY = newSeq[T](sbCap)
  f.scratch.sbPosZ = newSeq[T](sbCap)
  f.scratch.ffSlab.reserveSlab(nf, ms)
  f.scratch.sbSlab.reserveSlab(nf, ms)

  f.scratch.mortonEntries = newSeqOfCap[tuple[key: uint64, idx: int32]](nf)
  f.scratch.mortonRadixScratch = newSeqOfCap[tuple[key: uint64, idx: int32]](nf)
  f.scratch.mortonTmpPos = newSeqOfCap[Vec3[T]](nf)
  f.scratch.mortonTmpVel = newSeqOfCap[Vec3[T]](nf)
  f.scratch.mortonTmpIds = newSeqOfCap[int32](nf)
  f.scratch.mortonTmpPhaseId = newSeqOfCap[uint16](nf)
  f.scratch.mortonTmpMass = newSeqOfCap[T](nf)
  f.scratch.mortonTmpInvMass = newSeqOfCap[T](nf)
  if f.hasActiveRheology():
    f.ensureRheologyScratch(nf)
  if f.hasActiveDarcy():
    f.ensureDarcyScratch(nf)
  if f.hasActiveThermal():
    f.ensureThermalScratch(nf)
  if f.hasActiveMarangoni() or f.hasActiveInterfacialTension() or f.hasActiveThermalSurfaceBc() or f.hasActiveThermalExpansion():
    f.ensureSurfaceScratch(nf)

proc initPbfFluid*[T: SomeFloat](
  cfg: PbfConfig[T] = defaultPbfConfig[T]();
  particleCap: int = 1024;
): PbfFluidSystem[T] =
  let h = cfg.supportScale * cfg.particleSpacing
  let k = initFluidKernel[T](h, cfg.kernelKind)
  let sp = cfg.particleSpacing
  let m = cfg.restDensity * sp * sp * sp
  let cap = max(16, particleCap)
  result = PbfFluidSystem[T](
    cfg: cfg,
    kernel: k,
    particleMass: m,
    invParticleMass: T(1) / m,
    pos: newSeqOfCap[Vec3[T]](cap),
    vel: newSeqOfCap[Vec3[T]](cap),
    staticBoundaryPos: @[],
    staticBoundaryPsi: @[],
    fluidGrid: initFluidHashGrid[T](h, cap),
    staticGrid: initFluidHashGrid[T](h, 256),
    staticGridDirty: true,
    wetting: defaultWettingModel[T](),
    xiWallFlux: T(XiWallFluxDirectedWendlandC2),
    xiWallFluxIso: T(XiWallFluxIsotropicWendlandC2),
  )
  result.reserveFluidScratch(cap, 256, 64)

proc backfillMultiphaseParticles[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let n = f.pos.len
  if f.phaseId.len < n:
    let sp = f.cfg.particleSpacing
    let vol0 = sp * sp * sp
    let rho0 = if f.phases.len > 0: f.phases[0].restDensity else: f.cfg.restDensity
    let m0 = rho0 * vol0
    let invM0 = T(1) / m0
    let oldLen = f.phaseId.len
    f.phaseId.setLen(n)
    f.pMass.setLen(n)
    f.pInvMass.setLen(n)
    for i in oldLen ..< n:
      f.phaseId[i] = 0'u16
      f.pMass[i] = m0
      f.pInvMass[i] = invM0

proc addFluidPhase*[T: SomeFloat](f: var PbfFluidSystem[T]; def: FluidPhaseDef[T]): uint16 =
  ## Registers a fluid material phase and enables volume-fraction multiphase mode.
  ## Backfills any existing particles to phase 0 with `f.cfg.restDensity` if needed,
  ## and resizes `cohesionMatrix` (if non-empty) preserving existing entries.
  assert def.restDensity > T(0), "FluidPhaseDef.restDensity must be positive"
  let oldP = f.phases.len
  if oldP == 0 and f.pos.len > 0:
    # Backfill existing single-phase particles with f.cfg.restDensity
    let n = f.pos.len
    let sp = f.cfg.particleSpacing
    let m0 = f.cfg.restDensity * sp * sp * sp
    let invM0 = T(1) / m0
    f.phaseId.setLen(n)
    f.pMass.setLen(n)
    f.pInvMass.setLen(n)
    for i in 0 ..< n:
      f.phaseId[i] = 0'u16
      f.pMass[i] = m0
      f.pInvMass[i] = invM0
  f.phases.add(def)
  f.isMultiphase = true
  if def.rheology.kind != rkNone or def.thermalVisc.kind != tvkNone:
    f.ensureRheologyScratch(max(16, max(f.pos.len, f.scratch.predX.len)))
  if def.thermal.enabled or def.thermalSurfaceBc.enabled:
    f.ensureThermalScratch(max(16, max(f.pos.len, f.scratch.predX.len)))
  if def.darcy.kind != dpkNone:
    f.ensureDarcyScratch(max(16, max(f.pos.len, f.scratch.predX.len)))
  if def.marangoni.kind != mkNone or def.thermalSurfaceBc.enabled or def.buoyancy.kind == tbkThermalExpansion or (def.wetting.enabled and def.wetting.sigma0 > T(0)):
    f.ensureSurfaceScratch(max(16, max(f.pos.len, f.scratch.predX.len)))
  let newP = f.phases.len
  if f.cohesionMatrix.len > 0 and oldP > 0:
    var newMat = newSeq[T](newP * newP)
    for r in 0 ..< oldP:
      for c in 0 ..< oldP:
        newMat[r * newP + c] = f.cohesionMatrix[r * oldP + c]
    f.cohesionMatrix = newMat
  if f.interfacialTensionMatrix.len > 0 and oldP > 0:
    var newInt = newSeq[InterfacialTensionPairDef[T]](newP * newP)
    for idx in 0 ..< newInt.len:
      newInt[idx] = defaultInterfacialTensionPair[T]()
    for r in 0 ..< oldP:
      for c in 0 ..< oldP:
        newInt[r * newP + c] = f.interfacialTensionMatrix[r * oldP + c]
    f.interfacialTensionMatrix = newInt
  if f.interfacialWettingAngles.len > 0 and oldP > 0:
    var newAng = newSeq[T](newP * newP)
    for idx in 0 ..< newAng.len: newAng[idx] = T(PI * 0.5)
    for r in 0 ..< oldP:
      for c in 0 ..< oldP:
        newAng[r * newP + c] = f.interfacialWettingAngles[r * oldP + c]
    f.interfacialWettingAngles = newAng
  result = uint16(newP - 1)

proc setPhaseInterfacialTension*[T: SomeFloat](
  f: var PbfFluidSystem[T]; p, q: uint16; def: InterfacialTensionPairDef[T]
) =
  ## Sets symmetric liquid-liquid interfacial tension pair def[p, q] = def[q, p] = def.
  ## Diagonal entries (p == q) are ignored during interfacial tensor assembly.
  let nP = f.phases.len
  assert int(p) < nP and int(q) < nP, "Phase index out of range"
  if f.interfacialTensionMatrix.len != nP * nP:
    f.interfacialTensionMatrix.setLen(nP * nP)
    for idx in 0 ..< f.interfacialTensionMatrix.len:
      f.interfacialTensionMatrix[idx] = defaultInterfacialTensionPair[T]()
  f.interfacialTensionMatrix[int(p) * nP + int(q)] = def
  f.interfacialTensionMatrix[int(q) * nP + int(p)] = def
  if p != q and (def.sigma0 != T(0) or def.sigmaT != T(0)):
    f.ensureSurfaceScratch(max(16, max(f.pos.len, f.scratch.predX.len)))

proc setWetting*[T: SomeFloat](f: var PbfFluidSystem[T]; w: WettingModel[T]) =
  ## Configures single-phase (or default fallback) Triple-Line CSS wetting model.
  f.wetting = w
  if w.enabled and w.sigma0 > T(0):
    f.ensureSurfaceScratch(max(16, max(f.pos.len, f.scratch.predX.len)))

proc setPhaseWetting*[T: SomeFloat](f: var PbfFluidSystem[T]; phaseIdx: int; w: WettingModel[T]) =
  ## Configures per-phase free-surface Triple-Line CSS wetting model.
  assert phaseIdx >= 0 and phaseIdx < f.phases.len, "Phase index out of range"
  f.phases[phaseIdx].wetting = w
  if w.enabled and w.sigma0 > T(0):
    f.ensureSurfaceScratch(max(16, max(f.pos.len, f.scratch.predX.len)))

proc setInterfacialWetting*[T: SomeFloat](f: var PbfFluidSystem[T]; p, q: int; contactAngleRad: T) =
  ## Configures supplementary multi-phase liquid-liquid-solid contact angle matrix:
  ## stores theta at [p * P + q] and (PI - theta) at [q * P + p].
  let nP = f.phases.len
  assert p >= 0 and p < nP and q >= 0 and q < nP, "Phase index out of range"
  if f.interfacialWettingAngles.len != nP * nP:
    f.interfacialWettingAngles.setLen(nP * nP)
    for idx in 0 ..< f.interfacialWettingAngles.len:
      f.interfacialWettingAngles[idx] = T(PI * 0.5)
  if p != q:
    f.interfacialWettingAngles[p * nP + q] = contactAngleRad
    f.interfacialWettingAngles[q * nP + p] = T(PI) - contactAngleRad
    f.hasInterfacialWetting = true
    f.ensureSurfaceScratch(max(16, max(f.pos.len, f.scratch.predX.len)))

proc setStaticBoundaryThermalProps*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  bIdx: int;
  temp, kWall, hRobin, qFlux: T;
  normal: Vec3[T] = zeroVec3[T]();
) =
  ## Configures per-static-boundary-particle heterogeneous thermal properties:
  ## temperature T_b, conductivity k_b (0 = adiabatic), Robin coefficient h_b,
  ## imposed heat flux q''_b (W/m^2, positive heats fluid), and optional inward wall normal.
  let n = f.staticBoundaryPos.len
  assert bIdx >= 0 and bIdx < n, "Static boundary index out of range"
  if f.staticBoundaryTemp.len != n:
    let tDef = if f.isMultiphase and f.phases.len > 0: f.phases[0].thermal.tRef else: f.cfg.thermal.tRef
    let oldLen = f.staticBoundaryTemp.len
    f.staticBoundaryTemp.setLen(n)
    for k in oldLen ..< n: f.staticBoundaryTemp[k] = tDef
  if f.staticBoundaryConductivityPerParticle.len != n:
    let oldLen = f.staticBoundaryConductivityPerParticle.len
    f.staticBoundaryConductivityPerParticle.setLen(n)
    for k in oldLen ..< n: f.staticBoundaryConductivityPerParticle[k] = f.staticBoundaryConductivity
  if f.staticBoundaryRobinH.len != n:
    let oldLen = f.staticBoundaryRobinH.len
    f.staticBoundaryRobinH.setLen(n)
    for k in oldLen ..< n: f.staticBoundaryRobinH[k] = T(0)
  if f.staticBoundaryImposedFlux.len != n:
    let oldLen = f.staticBoundaryImposedFlux.len
    f.staticBoundaryImposedFlux.setLen(n)
    for k in oldLen ..< n: f.staticBoundaryImposedFlux[k] = T(0)
  if f.staticBoundaryNormal.len != n:
    let oldLen = f.staticBoundaryNormal.len
    f.staticBoundaryNormal.setLen(n)
    for k in oldLen ..< n: f.staticBoundaryNormal[k] = zeroVec3[T]()
  f.staticBoundaryTemp[bIdx] = temp
  f.staticBoundaryConductivityPerParticle[bIdx] = kWall
  f.staticBoundaryRobinH[bIdx] = hRobin
  f.staticBoundaryImposedFlux[bIdx] = qFlux
  let nLen2 = lengthSq(normal)
  f.staticBoundaryNormal[bIdx] = if nLen2 > T(1e-12): normal * (T(1) / sqrt(nLen2)) else: zeroVec3[T]()

proc setPhaseCohesion*[T: SomeFloat](f: var PbfFluidSystem[T]; p, q: uint16; gamma: T) =
  ## Sets symmetric Akinci (2013) inter-phase cohesion coefficient `gamma[p, q] = gamma[q, p] = gamma`.
  let nP = f.phases.len
  assert int(p) < nP and int(q) < nP, "Phase index out of range"
  if f.cohesionMatrix.len != nP * nP:
    f.cohesionMatrix = newSeq[T](nP * nP)
  f.cohesionMatrix[int(p) * nP + int(q)] = gamma
  f.cohesionMatrix[int(q) * nP + int(p)] = gamma

proc addFluidParticle*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  pos: Vec3[T];
  vel: Vec3[T] = zeroVec3[T]();
) =
  f.pos.add(pos)
  f.vel.add(vel)
  if f.isMultiphase:
    let sp = f.cfg.particleSpacing
    let rho0 = if f.phases.len > 0: f.phases[0].restDensity else: f.cfg.restDensity
    let m0 = rho0 * sp * sp * sp
    f.phaseId.add(0'u16)
    f.pMass.add(m0)
    f.pInvMass.add(T(1) / m0)
  if f.hasActiveThermal() or f.hasActiveBuoyancy() or f.hasActiveMarangoni() or f.temp.len > 0:
    let tp = if f.isMultiphase and f.phases.len > 0: f.phases[0].thermal else: f.cfg.thermal
    if hasBoilingPhase(tp):
      let h = enthalpyFromTemp3Phase(tp, tp.tRef, T(0))
      let st = evalEnthalpyState3Phase(tp, h)
      f.temp.add(st.temp)
      f.enthalpy.add(h)
      f.liquidFrac.add(st.liquidFrac)
      if f.vaporFrac.len > 0 or f.hasAnyVaporState(): f.vaporFrac.add(st.vaporFrac)
    else:
      let h = enthalpyFromTemp(tp, tp.tRef)
      let st = evalEnthalpyState(tp, h)
      f.temp.add(st.temp)
      f.enthalpy.add(h)
      f.liquidFrac.add(st.liquidFrac)
      if f.vaporFrac.len > 0 or f.hasAnyVaporState(): f.vaporFrac.add(T(0))
  elif f.vaporFrac.len > 0 or f.hasAnyVaporState():
    f.vaporFrac.add(T(0))
  # Slice 31: keep lazily allocated NCG / cavitation arrays synchronized with pos
  if f.gasFrac.len > 0:
    while f.gasFrac.len < f.pos.len: f.gasFrac.add(T(0))
  if f.bubbleR.len > 0:
    while f.bubbleR.len < f.pos.len:
      f.bubbleR.add(T(1e-5)); f.bubbleRDot.add(T(0)); f.bubbleR0.add(T(1e-5))
      f.bubblePGas0.add(T(0)); f.cavAcImpulse.add(T(0)); f.cavEAvail.add(T(0))
      f.cavAcImpulseSigned.add(T(0)); f.cavEAcoustic.add(T(0))
      f.cavSPeak.add(T(0)); f.cavTPeakRel.add(T(0))
  if f.cavVdotMean.len > 0:
    while f.cavVdotMean.len < f.pos.len: f.cavVdotMean.add(T(0))
  if f.cavSMeanPrev.len > 0:
    while f.cavSMeanPrev.len < f.pos.len: f.cavSMeanPrev.add(T(0))
  if f.hasActiveCavitation():
    while f.vaporFrac.len < f.pos.len: f.vaporFrac.add(T(0))
  # Slice 32: keep lazily allocated soot / particle-cloud / combustion arrays synchronized with pos
  if f.sootFv.len > 0:
    while f.sootFv.len < f.pos.len: f.sootFv.add(T(0))
  if f.partFv.len > 0:
    while f.partFv.len < f.pos.len: f.partFv.add(T(0))
  if f.partFvBins.len > 0:
    var zeroBins: array[MaxFlakeSizeBins, T]
    while f.partFvBins.len < f.pos.len: f.partFvBins.add(zeroBins)
  if f.fuelFrac.len > 0:
    while f.fuelFrac.len < f.pos.len: f.fuelFrac.add(T(0))
  if f.oxFrac.len > 0:
    while f.oxFrac.len < f.pos.len: f.oxFrac.add(T(0))
  if f.combHeatJ.len > 0:
    while f.combHeatJ.len < f.pos.len: f.combHeatJ.add(T(0))
  # Slice 34 (Trap 7): keep lazily allocated 2-step combustion species synchronized with pos
  if f.coFrac.len > 0:
    while f.coFrac.len < f.pos.len: f.coFrac.add(T(0))
  if f.co2Frac.len > 0:
    while f.co2Frac.len < f.pos.len: f.co2Frac.add(T(0))
  if f.h2oFrac.len > 0:
    while f.h2oFrac.len < f.pos.len: f.h2oFrac.add(T(0))

proc addFluidParticle*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  pos: Vec3[T];
  vel: Vec3[T];
  phase: uint16;
) =
  assert int(phase) < f.phases.len, "Phase index out of range; call addFluidPhase first"
  f.isMultiphase = true
  f.backfillMultiphaseParticles()
  let sp = f.cfg.particleSpacing
  let m = f.phases[int(phase)].restDensity * sp * sp * sp
  f.pos.add(pos)
  f.vel.add(vel)
  f.phaseId.add(phase)
  f.pMass.add(m)
  f.pInvMass.add(T(1) / m)
  if f.hasActiveThermal() or f.hasActiveBuoyancy() or f.hasActiveMarangoni() or f.temp.len > 0:
    let tp = f.phases[int(phase)].thermal
    if hasBoilingPhase(tp):
      let h = enthalpyFromTemp3Phase(tp, tp.tRef, T(0))
      let st = evalEnthalpyState3Phase(tp, h)
      f.temp.add(st.temp)
      f.enthalpy.add(h)
      f.liquidFrac.add(st.liquidFrac)
      if f.vaporFrac.len > 0 or f.hasAnyVaporState(): f.vaporFrac.add(st.vaporFrac)
    else:
      let h = enthalpyFromTemp(tp, tp.tRef)
      let st = evalEnthalpyState(tp, h)
      f.temp.add(st.temp)
      f.enthalpy.add(h)
      f.liquidFrac.add(st.liquidFrac)
      if f.vaporFrac.len > 0 or f.hasAnyVaporState(): f.vaporFrac.add(T(0))
  elif f.vaporFrac.len > 0 or f.hasAnyVaporState():
    f.vaporFrac.add(T(0))
  # Slice 31: keep lazily allocated NCG / cavitation arrays synchronized with pos
  if f.gasFrac.len > 0:
    while f.gasFrac.len < f.pos.len: f.gasFrac.add(T(0))
  if f.bubbleR.len > 0:
    while f.bubbleR.len < f.pos.len:
      f.bubbleR.add(T(1e-5)); f.bubbleRDot.add(T(0)); f.bubbleR0.add(T(1e-5))
      f.bubblePGas0.add(T(0)); f.cavAcImpulse.add(T(0)); f.cavEAvail.add(T(0))
      f.cavAcImpulseSigned.add(T(0)); f.cavEAcoustic.add(T(0))
      f.cavSPeak.add(T(0)); f.cavTPeakRel.add(T(0))
  if f.cavVdotMean.len > 0:
    while f.cavVdotMean.len < f.pos.len: f.cavVdotMean.add(T(0))
  if f.cavSMeanPrev.len > 0:
    while f.cavSMeanPrev.len < f.pos.len: f.cavSMeanPrev.add(T(0))
  if f.hasActiveCavitation():
    while f.vaporFrac.len < f.pos.len: f.vaporFrac.add(T(0))
  # Slice 32: keep lazily allocated soot / particle-cloud / combustion arrays synchronized with pos
  if f.sootFv.len > 0:
    while f.sootFv.len < f.pos.len: f.sootFv.add(T(0))
  if f.partFv.len > 0:
    while f.partFv.len < f.pos.len: f.partFv.add(T(0))
  if f.partFvBins.len > 0:
    var zeroBins: array[MaxFlakeSizeBins, T]
    while f.partFvBins.len < f.pos.len: f.partFvBins.add(zeroBins)
  if f.fuelFrac.len > 0:
    while f.fuelFrac.len < f.pos.len: f.fuelFrac.add(T(0))
  if f.oxFrac.len > 0:
    while f.oxFrac.len < f.pos.len: f.oxFrac.add(T(0))
  if f.combHeatJ.len > 0:
    while f.combHeatJ.len < f.pos.len: f.combHeatJ.add(T(0))
  # Slice 34 (Trap 7): keep lazily allocated 2-step combustion species synchronized with pos
  if f.coFrac.len > 0:
    while f.coFrac.len < f.pos.len: f.coFrac.add(T(0))
  if f.co2Frac.len > 0:
    while f.co2Frac.len < f.pos.len: f.co2Frac.add(T(0))
  if f.h2oFrac.len > 0:
    while f.h2oFrac.len < f.pos.len: f.h2oFrac.add(T(0))

proc addFluidBox*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  minCorner: Vec3[T];
  nx, ny, nz: int;
  vel: Vec3[T] = zeroVec3[T]();
) =
  let sp = f.cfg.particleSpacing
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        f.addFluidParticle(
          vec3(
            minCorner.x + (T(ix) + T(0.5)) * sp,
            minCorner.y + (T(iy) + T(0.5)) * sp,
            minCorner.z + (T(iz) + T(0.5)) * sp,
          ),
          vel,
        )

proc addFluidBox*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  minCorner: Vec3[T];
  nx, ny, nz: int;
  phase: uint16;
  vel: Vec3[T] = zeroVec3[T]();
) =
  let sp = f.cfg.particleSpacing
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        f.addFluidParticle(
          vec3(
            minCorner.x + (T(ix) + T(0.5)) * sp,
            minCorner.y + (T(iy) + T(0.5)) * sp,
            minCorner.z + (T(iz) + T(0.5)) * sp,
          ),
          vel,
          phase,
        )

proc collectMultiPhysicsCflBounds*[T: SomeFloat](
  f: PbfFluidSystem[T]
): tuple[betaMax, dTMax, rhoMin, sigmaMax, sigmaTMax: T] =
  ## Deterministic IEEE-754 min/max bounds for opt-in multi-physics CFL (capillary/Marangoni/buoyancy).
  var rhoMin = f.cfg.restDensity
  var betaMax = T(0)
  var sigmaMax = T(0)
  var sigmaTMax = T(0)
  var dTMax = T(0)

  let hasT = f.temp.len == f.pos.len and f.pos.len > 0
  var tMin = T(0); var tMax = T(0)
  if hasT:
    tMin = f.temp[0]; tMax = f.temp[0]
    for i in 1 ..< f.pos.len:
      let ti = f.temp[i]
      if ti < tMin: tMin = ti
      if ti > tMax: tMax = ti
    dTMax = tMax - tMin

  if f.isMultiphase and f.phases.len > 0:
    rhoMin = f.phases[0].restDensity
    let nP = f.phases.len
    for p in 0 ..< nP:
      let ph = f.phases[p]
      if ph.restDensity > T(0) and ph.restDensity < rhoMin:
        rhoMin = ph.restDensity
      if ph.buoyancy.kind != tbkNone:
        let bAbs = abs(ph.buoyancy.beta)
        if bAbs > betaMax: betaMax = bAbs
        if hasT:
          let dtRef = max(abs(tMax - ph.buoyancy.tRef), abs(tMin - ph.buoyancy.tRef))
          if dtRef > dTMax: dTMax = dtRef
      if ph.marangoni.kind != mkNone:
        let sT = abs(ph.marangoni.sigmaT)
        if sT > sigmaTMax: sigmaTMax = sT
        if ph.marangoni.sigma0 > sigmaMax: sigmaMax = ph.marangoni.sigma0
        if hasT and sT > T(0):
          let dtRef = max(abs(tMax - ph.marangoni.tRef), abs(tMin - ph.marangoni.tRef))
          if dtRef > dTMax: dTMax = dtRef
      if ph.wetting.enabled and ph.wetting.sigma0 > sigmaMax:
        sigmaMax = ph.wetting.sigma0
      if ph.wetting.enabled and abs(ph.wetting.sigmaT) > sigmaTMax:
        sigmaTMax = abs(ph.wetting.sigmaT)
    if f.wetting.enabled and f.wetting.sigma0 > sigmaMax:
      sigmaMax = f.wetting.sigma0
    if f.wetting.enabled and abs(f.wetting.sigmaT) > sigmaTMax:
      sigmaTMax = abs(f.wetting.sigmaT)
    if f.interfacialTensionMatrix.len == nP * nP:
      for p in 0 ..< nP:
        for q in (p + 1) ..< nP:
          let pair = f.interfacialTensionMatrix[p * nP + q]
          if pair.sigma0 > sigmaMax: sigmaMax = pair.sigma0
          let sT = abs(pair.sigmaT)
          if sT > sigmaTMax: sigmaTMax = sT
          if hasT:
            let sLo = evalInterfacialSigma(pair, tMin)
            let sHi = evalInterfacialSigma(pair, tMax)
            if sLo > sigmaMax: sigmaMax = sLo
            if sHi > sigmaMax: sigmaMax = sHi
            if sT > T(0):
              let dtRef = max(abs(tMax - pair.tRef), abs(tMin - pair.tRef))
              if dtRef > dTMax: dTMax = dtRef
  else:
    if f.cfg.buoyancy.kind != tbkNone:
      betaMax = abs(f.cfg.buoyancy.beta)
      if hasT:
        dTMax = max(dTMax, max(abs(tMax - f.cfg.buoyancy.tRef), abs(tMin - f.cfg.buoyancy.tRef)))
    if f.cfg.marangoni.kind != mkNone:
      sigmaTMax = abs(f.cfg.marangoni.sigmaT)
      sigmaMax = max(sigmaMax, f.cfg.marangoni.sigma0)
      if hasT and sigmaTMax > T(0):
        dTMax = max(dTMax, max(abs(tMax - f.cfg.marangoni.tRef), abs(tMin - f.cfg.marangoni.tRef)))
    if f.wetting.enabled and f.wetting.sigma0 > sigmaMax:
      sigmaMax = f.wetting.sigma0
    if f.wetting.enabled and abs(f.wetting.sigmaT) > sigmaTMax:
      sigmaTMax = abs(f.wetting.sigmaT)
  (betaMax, dTMax, rhoMin, sigmaMax, sigmaTMax)

proc computeCflSubsteps*[T: SomeFloat](
  f: PbfFluidSystem[T];
  dt: T;
  extraMaxSpeed: T = T(0);
): int =
  ## Deterministic IEEE-754 max-speed (+ opt-in multi-physics) CFL substep estimator.
  ## Bitwise-identical regardless of thread count because max over IEEE-754 floats is associative.
  let minSub = max(1, f.cfg.cflMinSubsteps)
  let maxSub = max(minSub, f.cfg.cflMaxSubsteps)
  if dt <= T(0):
    return minSub
  let dx = f.cfg.particleSpacing
  let cfl = if f.cfg.cflFactor > T(0): f.cfg.cflFactor else: T(0.45)
  var maxV2 = T(0)
  for i in 0 ..< f.vel.len:
    let v2 = lengthSq(f.vel[i])
    if v2 > maxV2:
      maxV2 = v2
  let vFluid = sqrt(maxV2)
  let gMag = length(f.cfg.gravity)
  let mp = f.cfg.multiPhysicsCfl
  let anyMp = mp.enableCapillary or mp.enableMarangoni or mp.enableBuoyancy
  if not anyMp:
    let vBase = max(vFluid, extraMaxSpeed) + gMag * dt
    let vGravChar = sqrt(dx * gMag)
    let vMax = max(vBase, vGravChar)
    let denom = cfl * dx
    if vMax <= T(1e-12) or denom <= T(1e-12):
      return minSub
    let nEst = int(ceil((dt * vMax) / denom))
    return clamp(nEst, minSub, maxSub)
  let b = collectMultiPhysicsCflBounds(f)
  computeMultiPhysicsCflSubsteps(
    dt, dx, f.kernel.h, max(vFluid, extraMaxSpeed), gMag,
    b.betaMax, b.dTMax, b.rhoMin, b.sigmaMax, b.sigmaTMax,
    cfl, mp.cCap, minSub, maxSub, mp
  )

proc setStaticBoundaries*[T: SomeFloat](f: var PbfFluidSystem[T]; pts: openArray[Vec3[T]]) =
  f.staticBoundaryPos = @pts
  f.staticBoundaryPsi = computeAkinciPsi(f.staticBoundaryPos, f.kernel, f.cfg.restDensity)
  if f.staticGrid.tableSize < f.staticBoundaryPos.len * 2:
    f.staticGrid = initFluidHashGrid[T](f.kernel.h, max(256, f.staticBoundaryPos.len))
  f.staticGridDirty = true

func computeCubicLatticeKernelSum*[T: SomeFloat](
  supportScale: T;
  kernelKind: FluidKernelKind = fkWendlandC2;
): T =
  ## Evaluates the dimensionless 3D cubic-lattice kernel sum
  ## `sum_{k in Z^3, |k| < supportScale} W(|k|, supportScale)`.
  ## Strictly opt-in helper for lattice-normalized PBF initialization.
  assert supportScale > T(0), "supportScale must be positive"
  let k = initFluidKernel[T](supportScale, kernelKind)
  let rMax = int(ceil(float64(supportScale)))
  var sum = T(0)
  for ix in -rMax .. rMax:
    let fx = T(ix)
    for iy in -rMax .. rMax:
      let fy = T(iy)
      for iz in -rMax .. rMax:
        let fz = T(iz)
        let r2 = fx * fx + fy * fy + fz * fz
        if r2 < supportScale * supportScale:
          sum += evalW(k, sqrt(r2))
  sum

proc normalizeLatticeParticleMass*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  ## Opt-in lattice mass normalization: scales `particleMass` by `1 / lSum` so an
  ## infinite uniform cubic lattice starts at exact `restDensity` with zero initial
  ## geometric pushout velocity. Leaves default `initPbfFluid` behavior unchanged.
  let lSum = computeCubicLatticeKernelSum[T](f.cfg.supportScale, f.cfg.kernelKind)
  let sp = f.cfg.particleSpacing
  f.particleMass = (f.cfg.restDensity * sp * sp * sp) / lSum
  f.invParticleMass = T(1) / f.particleMass

proc setUniformStaticBoundaries*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  pts: openArray[Vec3[T]];
  psiValue: T;
) =
  ## Opt-in uniform-volume static boundary setter for multi-layer tank walls:
  ## assigns constant volume weight `psiValue` (typically `f.particleMass`) to every
  ## static boundary particle and marks `staticGridDirty = true`.
  f.staticBoundaryPos = @pts
  f.staticBoundaryPsi = newSeq[T](pts.len)
  for i in 0 ..< pts.len:
    f.staticBoundaryPsi[i] = psiValue
  if f.staticGrid.tableSize < f.staticBoundaryPos.len * 2:
    f.staticGrid = initFluidHashGrid[T](f.kernel.h, max(256, f.staticBoundaryPos.len))
  f.staticGridDirty = true

proc appendStaticBoundaries*[T: SomeFloat](f: var PbfFluidSystem[T]; pts: openArray[Vec3[T]]) =
  for p in pts:
    f.staticBoundaryPos.add(p)
  f.staticBoundaryPsi = computeAkinciPsi(f.staticBoundaryPos, f.kernel, f.cfg.restDensity)
  if f.staticGrid.tableSize < f.staticBoundaryPos.len * 2:
    f.staticGrid = initFluidHashGrid[T](f.kernel.h, max(256, f.staticBoundaryPos.len))
  f.staticGridDirty = true

func mortonEntryKey(item: tuple[key: uint64, idx: int32]): uint64 {.nimcall, gcsafe.} =
  item.key

proc sortParticlesMorton*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  ## Reorders fluid particles (`pos`, `vel`, and optional `particleIds`) along a
  ## 3D Morton Z-order curve using cell coordinates relative to the current AABB minimum.
  ## Uses deterministic 64-bit LSD radix sort with zero steady-state allocations.
  let n = f.pos.len
  if n <= 1:
    return
  let invH = f.kernel.invH
  var minX = int32(floor(f.pos[0].x * invH))
  var minY = int32(floor(f.pos[0].y * invH))
  var minZ = int32(floor(f.pos[0].z * invH))
  for i in 1 ..< n:
    let ix = int32(floor(f.pos[i].x * invH))
    let iy = int32(floor(f.pos[i].y * invH))
    let iz = int32(floor(f.pos[i].z * invH))
    if ix < minX: minX = ix
    if iy < minY: minY = iy
    if iz < minZ: minZ = iz

  if f.scratch.mortonEntries.len != n:
    f.scratch.mortonEntries.setLen(n)
  if f.scratch.mortonRadixScratch.len < n:
    f.scratch.mortonRadixScratch.setLen(n)
  if f.scratch.mortonTmpPos.len < n:
    f.scratch.mortonTmpPos.setLen(n)
  if f.scratch.mortonTmpVel.len < n:
    f.scratch.mortonTmpVel.setLen(n)

  for i in 0 ..< n:
    let ix = int32(floor(f.pos[i].x * invH))
    let iy = int32(floor(f.pos[i].y * invH))
    let iz = int32(floor(f.pos[i].z * invH))
    f.scratch.mortonEntries[i] = (mortonCellKeyRelative(ix, iy, iz, minX, minY, minZ), int32(i))

  radixSortByKey(f.scratch.mortonEntries, f.scratch.mortonRadixScratch, mortonEntryKey)

  for i in 0 ..< n:
    let src = int(f.scratch.mortonEntries[i].idx)
    f.scratch.mortonTmpPos[i] = f.pos[src]
    f.scratch.mortonTmpVel[i] = f.vel[src]
  for i in 0 ..< n:
    f.pos[i] = f.scratch.mortonTmpPos[i]
    f.vel[i] = f.scratch.mortonTmpVel[i]

  if f.particleIds.len == n:
    if f.scratch.mortonTmpIds.len < n:
      f.scratch.mortonTmpIds.setLen(n)
    for i in 0 ..< n:
      let src = int(f.scratch.mortonEntries[i].idx)
      f.scratch.mortonTmpIds[i] = f.particleIds[src]
    for i in 0 ..< n:
      f.particleIds[i] = f.scratch.mortonTmpIds[i]

  if f.isMultiphase and f.phaseId.len == n:
    if f.scratch.mortonTmpPhaseId.len < n:
      f.scratch.mortonTmpPhaseId.setLen(n)
    if f.scratch.mortonTmpMass.len < n:
      f.scratch.mortonTmpMass.setLen(n)
    if f.scratch.mortonTmpInvMass.len < n:
      f.scratch.mortonTmpInvMass.setLen(n)
    for i in 0 ..< n:
      let src = int(f.scratch.mortonEntries[i].idx)
      f.scratch.mortonTmpPhaseId[i] = f.phaseId[src]
      f.scratch.mortonTmpMass[i] = f.pMass[src]
      f.scratch.mortonTmpInvMass[i] = f.pInvMass[src]
    for i in 0 ..< n:
      f.phaseId[i] = f.scratch.mortonTmpPhaseId[i]
      f.pMass[i] = f.scratch.mortonTmpMass[i]
      f.pInvMass[i] = f.scratch.mortonTmpInvMass[i]

  if f.temp.len == n and f.enthalpy.len == n and f.liquidFrac.len == n:
    if f.scratch.mortonTmpTemp.len < n:
      f.scratch.mortonTmpTemp.setLen(n)
      f.scratch.mortonTmpEnthalpy.setLen(n)
      f.scratch.mortonTmpLiquidFrac.setLen(n)
    for i in 0 ..< n:
      let src = int(f.scratch.mortonEntries[i].idx)
      f.scratch.mortonTmpTemp[i] = f.temp[src]
      f.scratch.mortonTmpEnthalpy[i] = f.enthalpy[src]
      f.scratch.mortonTmpLiquidFrac[i] = f.liquidFrac[src]
    for i in 0 ..< n:
      f.temp[i] = f.scratch.mortonTmpTemp[i]
      f.enthalpy[i] = f.scratch.mortonTmpEnthalpy[i]
      f.liquidFrac[i] = f.scratch.mortonTmpLiquidFrac[i]
  if f.vaporFrac.len == n:
    if f.scratch.mortonTmpVaporFrac.len < n:
      f.scratch.mortonTmpVaporFrac.setLen(n)
    for i in 0 ..< n:
      let src = int(f.scratch.mortonEntries[i].idx)
      f.scratch.mortonTmpVaporFrac[i] = f.vaporFrac[src]
    for i in 0 ..< n:
      f.vaporFrac[i] = f.scratch.mortonTmpVaporFrac[i]

  # Slice 31: permute lazily allocated NCG / cavitation arrays (Trap 3)
  template permuteSlice31(field, tmp: untyped) =
    if f.field.len == n:
      if f.scratch.tmp.len < n:
        f.scratch.tmp.setLen(n)
      for i in 0 ..< n:
        f.scratch.tmp[i] = f.field[int(f.scratch.mortonEntries[i].idx)]
      for i in 0 ..< n:
        f.field[i] = f.scratch.tmp[i]
  permuteSlice31(gasFrac, mortonTmpGasFrac)
  permuteSlice31(bubbleR, mortonTmpBubbleR)
  permuteSlice31(bubbleRDot, mortonTmpBubbleRDot)
  permuteSlice31(bubbleR0, mortonTmpBubbleR0)
  permuteSlice31(bubblePGas0, mortonTmpBubblePGas0)
  permuteSlice31(cavAcImpulse, mortonTmpCavAcImpulse)
  permuteSlice31(cavEAvail, mortonTmpCavEAvail)
  # Slice 33: permute lazily allocated cavitation acoustic telemetry arrays (Trap 1)
  permuteSlice31(cavAcImpulseSigned, mortonTmpCavAcImpulseSigned)
  permuteSlice31(cavEAcoustic, mortonTmpCavEAcoustic)
  permuteSlice31(cavSPeak, mortonTmpCavSPeak)
  permuteSlice31(cavTPeakRel, mortonTmpCavTPeakRel)
  # Slice 32: permute lazily allocated soot / particle-cloud / combustion arrays (Trap 6)
  permuteSlice31(sootFv, mortonTmpSootFv)
  permuteSlice31(partFv, mortonTmpPartFv)
  if f.partFvBins.len == n:
    if f.scratch.mortonTmpPartFvBins.len != n:
      f.scratch.mortonTmpPartFvBins.setLen(n)
    for i in 0 ..< n:
      f.scratch.mortonTmpPartFvBins[i] = f.partFvBins[int(f.scratch.mortonEntries[i].idx)]
    swap(f.partFvBins, f.scratch.mortonTmpPartFvBins)
  permuteSlice31(fuelFrac, mortonTmpFuelFrac)
  permuteSlice31(oxFrac, mortonTmpOxFrac)
  permuteSlice31(combHeatJ, mortonTmpCombHeatJ)
  # Slice 34 (Trap 7): permute lazily allocated 2-step combustion species arrays
  permuteSlice31(coFrac, mortonTmpCoFrac)
  permuteSlice31(co2Frac, mortonTmpCo2Frac)
  permuteSlice31(h2oFrac, mortonTmpH2oFrac)
  # Slice 35 (Trap 8): permute lazily allocated Secondary Bjerknes arrays
  permuteSlice31(cavVdotMean, mortonTmpCavVdotMean)
  permuteSlice31(cavSMeanPrev, mortonTmpCavSMeanPrev)

proc sortStaticBoundariesMortonInternal[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let n = f.staticBoundaryPos.len
  if n <= 1:
    return
  let invH = f.kernel.invH
  var minX = int32(floor(f.staticBoundaryPos[0].x * invH))
  var minY = int32(floor(f.staticBoundaryPos[0].y * invH))
  var minZ = int32(floor(f.staticBoundaryPos[0].z * invH))
  for i in 1 ..< n:
    let ix = int32(floor(f.staticBoundaryPos[i].x * invH))
    let iy = int32(floor(f.staticBoundaryPos[i].y * invH))
    let iz = int32(floor(f.staticBoundaryPos[i].z * invH))
    if ix < minX: minX = ix
    if iy < minY: minY = iy
    if iz < minZ: minZ = iz

  if f.scratch.sbMortonEntries.len != n:
    f.scratch.sbMortonEntries.setLen(n)
    f.scratch.sbMortonRadixScratch.setLen(n)
    f.scratch.sbMortonTmpPos.setLen(n)
    f.scratch.sbMortonTmpPsi.setLen(n)
  for i in 0 ..< n:
    let ix = int32(floor(f.staticBoundaryPos[i].x * invH))
    let iy = int32(floor(f.staticBoundaryPos[i].y * invH))
    let iz = int32(floor(f.staticBoundaryPos[i].z * invH))
    f.scratch.sbMortonEntries[i] = (mortonCellKeyRelative(ix, iy, iz, minX, minY, minZ), int32(i))

  radixSortByKey(f.scratch.sbMortonEntries, f.scratch.sbMortonRadixScratch, mortonEntryKey)

  let hasTemp = f.staticBoundaryTemp.len == n
  let hasCond = f.staticBoundaryConductivityPerParticle.len == n
  let hasRob = f.staticBoundaryRobinH.len == n
  let hasFlux = f.staticBoundaryImposedFlux.len == n
  let hasNorm = f.staticBoundaryNormal.len == n
  let hasFoul = f.sbFoulVol.len == n
  let hasBedBins = f.sbBedVolBins.len == n
  if hasTemp and f.scratch.sbMortonTmpTemp.len != n: f.scratch.sbMortonTmpTemp.setLen(n)
  if hasFoul and f.scratch.sbMortonTmpFoulVol.len != n: f.scratch.sbMortonTmpFoulVol.setLen(n)
  if hasBedBins and f.scratch.sbMortonTmpBedVolBins.len != n: f.scratch.sbMortonTmpBedVolBins.setLen(n)
  if hasCond and f.scratch.sbMortonTmpCond.len != n: f.scratch.sbMortonTmpCond.setLen(n)
  if hasRob and f.scratch.sbMortonTmpRobinH.len != n: f.scratch.sbMortonTmpRobinH.setLen(n)
  if hasFlux and f.scratch.sbMortonTmpImposedFlux.len != n: f.scratch.sbMortonTmpImposedFlux.setLen(n)
  if hasNorm and f.scratch.sbMortonTmpNormal.len != n: f.scratch.sbMortonTmpNormal.setLen(n)

  for i in 0 ..< n:
    let src = int(f.scratch.sbMortonEntries[i].idx)
    f.scratch.sbMortonTmpPos[i] = f.staticBoundaryPos[src]
    f.scratch.sbMortonTmpPsi[i] = f.staticBoundaryPsi[src]
    if hasTemp: f.scratch.sbMortonTmpTemp[i] = f.staticBoundaryTemp[src]
    if hasCond: f.scratch.sbMortonTmpCond[i] = f.staticBoundaryConductivityPerParticle[src]
    if hasRob: f.scratch.sbMortonTmpRobinH[i] = f.staticBoundaryRobinH[src]
    if hasFlux: f.scratch.sbMortonTmpImposedFlux[i] = f.staticBoundaryImposedFlux[src]
    if hasNorm: f.scratch.sbMortonTmpNormal[i] = f.staticBoundaryNormal[src]
    if hasFoul: f.scratch.sbMortonTmpFoulVol[i] = f.sbFoulVol[src]
    if hasBedBins: f.scratch.sbMortonTmpBedVolBins[i] = f.sbBedVolBins[src]
  for i in 0 ..< n:
    f.staticBoundaryPos[i] = f.scratch.sbMortonTmpPos[i]
    f.staticBoundaryPsi[i] = f.scratch.sbMortonTmpPsi[i]
    if hasTemp: f.staticBoundaryTemp[i] = f.scratch.sbMortonTmpTemp[i]
    if hasCond: f.staticBoundaryConductivityPerParticle[i] = f.scratch.sbMortonTmpCond[i]
    if hasRob: f.staticBoundaryRobinH[i] = f.scratch.sbMortonTmpRobinH[i]
    if hasFlux: f.staticBoundaryImposedFlux[i] = f.scratch.sbMortonTmpImposedFlux[i]
    if hasNorm: f.staticBoundaryNormal[i] = f.scratch.sbMortonTmpNormal[i]
    if hasFoul: f.sbFoulVol[i] = f.scratch.sbMortonTmpFoulVol[i]
    if hasBedBins: f.sbBedVolBins[i] = f.scratch.sbMortonTmpBedVolBins[i]

proc sortStaticBoundariesMorton*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  ## Reorders static boundary particles (`staticBoundaryPos` and `staticBoundaryPsi`)
  ## along a 3D Morton Z-order curve and marks the static grid dirty.
  sortStaticBoundariesMortonInternal(f)
  f.staticGridDirty = true

proc refreshStaticGridIfDirty*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  if f.staticGridDirty:
    let ns = f.staticBoundaryPos.len
    if ns > 0:
      if f.cfg.mortonSortInterval > 0:
        sortStaticBoundariesMortonInternal(f)
      if f.staticGrid.tableSize < ns * 2:
        f.staticGrid = initFluidHashGrid[T](f.kernel.h, ns)
      if f.scratch.sbPosX.len < ns:
        f.scratch.sbPosX.setLen(ns)
        f.scratch.sbPosY.setLen(ns)
        f.scratch.sbPosZ.setLen(ns)
      for b in 0 ..< ns:
        f.scratch.sbPosX[b] = f.staticBoundaryPos[b].x
        f.scratch.sbPosY[b] = f.staticBoundaryPos[b].y
        f.scratch.sbPosZ[b] = f.staticBoundaryPos[b].z
      f.staticGrid.rebuildFluidGridSoa(
        f.scratch.sbPosX.toOpenArray(0, ns - 1),
        f.scratch.sbPosY.toOpenArray(0, ns - 1),
        f.scratch.sbPosZ.toOpenArray(0, ns - 1),
      )
    f.staticGridDirty = false

# --- Fused r-Cancelled Wendland C2 Simd4 Workers (ContigSlab Fast Path) ---

type
  SimdPbfCtx[T: SomeFloat] = object
    m, invM, rho0, invRho0, wSelf, omega, alphaTilde, relaxEps: T
    xsphC, vortEps, subDt: T
    cW, cGradW, invH, h2: T
    px, py, pz: ptr UncheckedArray[T]
    vx, vy, vz: ptr UncheckedArray[T]
    dpx, dpy, dpz: ptr UncheckedArray[T]
    vortX, vortY, vortZ, vortMag: ptr UncheckedArray[T]
    lam, dLam, rho: ptr UncheckedArray[T]
    sbx, sby, sbz, sbPsi: ptr UncheckedArray[T]
    hasStatic: bool
    ffMax, sbMax: int32
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    ffHasOv, sbHasOv: bool

func hsum4[T: SomeFloat](v: Float4[T]): T {.inline.} =
  ## Canonical binary-tree horizontal reduction for SSE2 == AVX2 == ORC bitwise determinism.
  let a = unpack4(v)
  ((a[0] + a[1]) + (a[2] + a[3]))

proc simdPassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let four4 = splat4(T(4))
  let invH4 = splat4(c.invH)
  let cW4 = splat4(c.cW)
  let cG4 = splat4(c.cGradW)
  let m4 = splat4(c.m)
  let mInvRho0 = c.m * c.invRho0
  let mInvRho4 = splat4(mInvRho0)
  let invRho4 = splat4(c.invRho0)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    var rhoAcc = splat4(T(0))
    var gxAcc = splat4(T(0)); var gyAcc = splat4(T(0)); var gzAcc = splat4(T(0))
    var sumGAcc = splat4(T(0))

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
      let d3 = d2 * d
      rhoAcc = rhoAcc + m4 * cW4 * (d2 * d2) * (one4 + four4 * q)
      let gScale = cG4 * d3 * mInvRho4
      let gx = rx * gScale
      let gy = ry * gScale
      let gz = rz * gScale
      gxAcc = gxAcc + gx; gyAcc = gyAcc + gy; gzAcc = gzAcc + gz
      sumGAcc = sumGAcc + (gx * gx + gy * gy + gz * gz)
      k += 4

    var rhoI = c.m * c.wSelf + hsum4(rhoAcc)
    var gxI = hsum4(gxAcc); var gyI = hsum4(gyAcc); var gzI = hsum4(gzAcc)
    var sumG = c.invM * hsum4(sumGAcc)

    template accumFluidScalar(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let r = sqrt(r2)
        let q = r * c.invH
        let d = T(1) - q
        let d2 = d * d
        rhoI += c.m * c.cW * (d2 * d2) * (T(1) + T(4) * q)
        let gs = c.cGradW * d2 * d * mInvRho0
        let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
        gxI += gx; gyI += gy; gzI += gz
        sumG += c.invM * (gx * gx + gy * gy + gz * gz)

    while k < fCnt:
      accumFluidScalar(c.ffSlab[fBase + k])
      inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]):
        accumFluidScalar(c.ffOvIdx[e])

    if c.hasStatic:
      var sRho = splat4(T(0))
      var sgx = splat4(T(0)); var sgy = splat4(T(0)); var sgz = splat4(T(0))
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var ks = 0
      while ks + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + ks]
        let b1 = c.sbSlab[sBase + ks + 1]
        let b2 = c.sbSlab[sBase + ks + 2]
        let b3 = c.sbSlab[sBase + ks + 3]
        let rx = pxv - set4(c.sbx[b0], c.sbx[b1], c.sbx[b2], c.sbx[b3])
        let ry = pyv - set4(c.sby[b0], c.sby[b1], c.sby[b2], c.sby[b3])
        let rz = pzv - set4(c.sbz[b0], c.sbz[b1], c.sbz[b2], c.sbz[b3])
        let psi = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let q = r * invH4
        let d = max4(zero4, one4 - q)
        let d2 = d * d
        sRho = sRho + psi * cW4 * (d2 * d2) * (one4 + four4 * q)
        let gs = cG4 * (d2 * d) * psi * invRho4
        sgx = sgx + rx * gs; sgy = sgy + ry * gs; sgz = sgz + rz * gs
        ks += 4
      rhoI += hsum4(sRho)
      gxI += hsum4(sgx); gyI += hsum4(sgy); gzI += hsum4(sgz)
      template accumStaticScalar(bIdx: int32) =
        let rx = pxi - c.sbx[bIdx]; let ry = pyi - c.sby[bIdx]; let rz = pzi - c.sbz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let r = sqrt(r2)
          let q = r * c.invH
          let d = T(1) - q
          let d2 = d * d
          let psiB = c.sbPsi[bIdx]
          rhoI += psiB * c.cW * (d2 * d2) * (T(1) + T(4) * q)
          let gs = c.cGradW * d2 * d * psiB * c.invRho0
          gxI += rx * gs; gyI += ry * gs; gzI += rz * gs
      while ks < sCnt:
        accumStaticScalar(c.sbSlab[sBase + ks])
        inc ks
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]):
          accumStaticScalar(c.sbOvIdx[e])

    sumG += c.invM * (gxI * gxI + gyI * gyI + gzI * gzI)
    c.rho[i] = rhoI
    let ci = rhoI * c.invRho0 - T(1)
    if ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
    else:
      var dl = -c.omega * (ci + c.alphaTilde * c.lam[i]) / (sumG + c.alphaTilde + c.relaxEps)
      let nl = min(T(0), c.lam[i] + dl)
      dl = nl - c.lam[i]
      c.lam[i] = nl
      c.dLam[i] = dl

proc simdPassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let invH4 = splat4(c.invH)
  let cG4 = splat4(c.cGradW * c.invRho0)
  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    let li = c.dLam[i]
    let liv = splat4(li)
    var dxAcc = splat4(T(0)); var dyAcc = splat4(T(0)); var dzAcc = splat4(T(0))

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
      let d = max4(zero4, one4 - r * invH4)
      let lj = set4(c.dLam[j0], c.dLam[j1], c.dLam[j2], c.dLam[j3])
      let s = cG4 * (d * d * d) * (liv + lj)
      dxAcc = dxAcc + rx * s; dyAcc = dyAcc + ry * s; dzAcc = dzAcc + rz * s
      k += 4

    var dpx = hsum4(dxAcc); var dpy = hsum4(dyAcc); var dpz = hsum4(dzAcc)
    template accumF(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let d = T(1) - sqrt(r2) * c.invH
        let s = c.cGradW * (d * d * d) * ((li + c.dLam[jIdx]) * c.invRho0)
        dpx += rx * s; dpy += ry * s; dpz += rz * s
    while k < fCnt:
      accumF(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]):
        accumF(c.ffOvIdx[e])

    if c.hasStatic and li != T(0):
      let sScale = c.cGradW * li * c.invM * c.invRho0
      let sScale4 = splat4(sScale)
      var sdx = splat4(T(0)); var sdy = splat4(T(0)); var sdz = splat4(T(0))
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var ks = 0
      while ks + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + ks]
        let b1 = c.sbSlab[sBase + ks + 1]
        let b2 = c.sbSlab[sBase + ks + 2]
        let b3 = c.sbSlab[sBase + ks + 3]
        let rx = pxv - set4(c.sbx[b0], c.sbx[b1], c.sbx[b2], c.sbx[b3])
        let ry = pyv - set4(c.sby[b0], c.sby[b1], c.sby[b2], c.sby[b3])
        let rz = pzv - set4(c.sbz[b0], c.sbz[b1], c.sbz[b2], c.sbz[b3])
        let psi = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let d = max4(zero4, one4 - r * invH4)
        let s = sScale4 * (d * d * d) * psi
        sdx = sdx + rx * s; sdy = sdy + ry * s; sdz = sdz + rz * s
        ks += 4
      dpx += hsum4(sdx); dpy += hsum4(sdy); dpz += hsum4(sdz)
      template accumS(bIdx: int32) =
        let rx = pxi - c.sbx[bIdx]; let ry = pyi - c.sby[bIdx]; let rz = pzi - c.sbz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let s = sScale * (d * d * d) * c.sbPsi[bIdx]
          dpx += rx * s; dpy += ry * s; dpz += rz * s
      while ks < sCnt:
        accumS(c.sbSlab[sBase + ks]); inc ks
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]):
          accumS(c.sbOvIdx[e])

    c.dpx[i] = dpx; c.dpy[i] = dpy; c.dpz[i] = dpz

proc simdApplyDpWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    c.px[i] += c.dpx[i]; c.py[i] += c.dpy[i]; c.pz[i] += c.dpz[i]

proc simdVortCurlWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let invH4 = splat4(c.invH)
  let cG4 = splat4(c.cGradW)
  let vol0 = c.m * c.invRho0
  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    let vxv = splat4(vxi); let vyv = splat4(vyi); let vzv = splat4(vzi)
    var wxA = splat4(T(0)); var wyA = splat4(T(0)); var wzA = splat4(T(0))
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
      let d = max4(zero4, one4 - r * invH4)
      let gs = cG4 * (d * d * d)
      let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
      let dvx = set4(c.vx[j0], c.vx[j1], c.vx[j2], c.vx[j3]) - vxv
      let dvy = set4(c.vy[j0], c.vy[j1], c.vy[j2], c.vy[j3]) - vyv
      let dvz = set4(c.vz[j0], c.vz[j1], c.vz[j2], c.vz[j3]) - vzv
      wxA = wxA + (dvy * gz - dvz * gy)
      wyA = wyA + (dvz * gx - dvx * gz)
      wzA = wzA + (dvx * gy - dvy * gx)
      k += 4
    var wx = hsum4(wxA); var wy = hsum4(wyA); var wz = hsum4(wzA)
    template accumV(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let d = T(1) - sqrt(r2) * c.invH
        let gs = c.cGradW * (d * d * d)
        let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
        let dvx = c.vx[jIdx] - vxi; let dvy = c.vy[jIdx] - vyi; let dvz = c.vz[jIdx] - vzi
        wx += dvy * gz - dvz * gy
        wy += dvz * gx - dvx * gz
        wz += dvx * gy - dvy * gx
    while k < fCnt: accumV(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumV(c.ffOvIdx[e])
    wx *= vol0; wy *= vol0; wz *= vol0
    c.vortX[i] = wx; c.vortY[i] = wy; c.vortZ[i] = wz
    c.vortMag[i] = sqrt(wx * wx + wy * wy + wz * wz)

proc simdVortXsphWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let four4 = splat4(T(4))
  let invH4 = splat4(c.invH)
  let cW4 = splat4(c.cW)
  let cG4 = splat4(c.cGradW)
  let minRho = c.rho0 * T(0.5)
  let minRho4 = splat4(minRho)
  let m4 = splat4(c.m)
  let vol0 = c.m * c.invRho0
  let vol04 = splat4(vol0)
  let doXsph = c.xsphC > T(0)
  let doVort = c.vortEps > T(0)
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    let vxv = splat4(vxi); let vyv = splat4(vyi); let vzv = splat4(vzi)
    var dxA = splat4(T(0)); var dyA = splat4(T(0)); var dzA = splat4(T(0))
    var exA = splat4(T(0)); var eyA = splat4(T(0)); var ezA = splat4(T(0))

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
      if doXsph:
        let w = cW4 * (d2 * d2) * (one4 + four4 * q)
        let rhoJ = max4(set4(c.rho[j0], c.rho[j1], c.rho[j2], c.rho[j3]), minRho4)
        let s = (m4 / rhoJ) * w
        dxA = dxA + (set4(c.vx[j0], c.vx[j1], c.vx[j2], c.vx[j3]) - vxv) * s
        dyA = dyA + (set4(c.vy[j0], c.vy[j1], c.vy[j2], c.vy[j3]) - vyv) * s
        dzA = dzA + (set4(c.vz[j0], c.vz[j1], c.vz[j2], c.vz[j3]) - vzv) * s
      if doVort:
        let vm = set4(c.vortMag[j0], c.vortMag[j1], c.vortMag[j2], c.vortMag[j3])
        let gs = cG4 * (d2 * d) * vm * vol04
        exA = exA + rx * gs; eyA = eyA + ry * gs; ezA = ezA + rz * gs
      k += 4

    var dvx = hsum4(dxA); var dvy = hsum4(dyA); var dvz = hsum4(dzA)
    var ex = hsum4(exA); var ey = hsum4(eyA); var ez = hsum4(ezA)

    template accumVX(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let r = sqrt(r2)
        let q = r * c.invH
        let d = T(1) - q
        let d2 = d * d
        if doXsph:
          let w = c.cW * (d2 * d2) * (T(1) + T(4) * q)
          let s = (c.m / max(c.rho[jIdx], minRho)) * w
          dvx += (c.vx[jIdx] - vxi) * s
          dvy += (c.vy[jIdx] - vyi) * s
          dvz += (c.vz[jIdx] - vzi) * s
        if doVort:
          let gs = c.cGradW * (d2 * d) * c.vortMag[jIdx] * vol0
          ex += rx * gs; ey += ry * gs; ez += rz * gs

    while k < fCnt: accumVX(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumVX(c.ffOvIdx[e])

    var vnx = vxi + dvx * c.xsphC
    var vny = vyi + dvy * c.xsphC
    var vnz = vzi + dvz * c.xsphC
    if doVort:
      let eLen = sqrt(ex * ex + ey * ey + ez * ez)
      if eLen > vortNormEps:
        let invE = T(1) / eLen
        let nx = ex * invE; let ny = ey * invE; let nz = ez * invE
        let wx = c.vortX[i]; let wy = c.vortY[i]; let wz = c.vortZ[i]
        vnx += (ny * wz - nz * wy) * c.vortEps * c.subDt
        vny += (nz * wx - nx * wz) * c.vortEps * c.subDt
        vnz += (nx * wy - ny * wx) * c.vortEps * c.subDt
    c.dpx[i] = vnx; c.dpy[i] = vny; c.dpz[i] = vnz


# --- Multiphase Volume-Fraction ContigSlab + Simd4 Workers (Slice 18) ---

type
  SimdMpPbfCtx[T: SomeFloat] = object
    vol0, invRho0Ref, wSelf, omega, alphaTilde, relaxEps, subDt: T
    cW, cGradW, invH, h, h2, normEps: T
    px, py, pz: ptr UncheckedArray[T]
    vx, vy, vz: ptr UncheckedArray[T]
    dpx, dpy, dpz: ptr UncheckedArray[T]
    vortX, vortY, vortZ, vortMag: ptr UncheckedArray[T]
    lam, dLam, rho: ptr UncheckedArray[T]
    pMass, pInvMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    nPhases: int
    cohesionMat: ptr UncheckedArray[T]
    hasCohesion: bool
    sbx, sby, sbz, sbPsi: ptr UncheckedArray[T]
    hasStatic: bool
    ffMax, sbMax: int32
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    ffHasOv, sbHasOv: bool

proc simdMultiphasePassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdMpPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let four4 = splat4(T(4))
  let invH4 = splat4(c.invH)
  let cW4 = splat4(c.cW)
  let cG4 = splat4(c.cGradW)
  let vol04 = splat4(c.vol0)
  let invRho0Ref4 = splat4(c.invRho0Ref)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    var phiA = splat4(T(0))
    var gxA = splat4(T(0)); var gyA = splat4(T(0)); var gzA = splat4(T(0))
    var sJ = splat4(T(0))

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
      phiA = phiA + cW4 * (d2 * d2) * (one4 + four4 * q) * vol04
      let gs = cG4 * (d2 * d) * vol04
      let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
      gxA = gxA + gx; gyA = gyA + gy; gzA = gzA + gz
      let wj = set4(c.pInvMass[j0], c.pInvMass[j1], c.pInvMass[j2], c.pInvMass[j3])
      sJ = sJ + wj * (gx * gx + gy * gy + gz * gz)
      k += 4

    var phi = c.vol0 * c.wSelf + hsum4(phiA)
    var gxI = hsum4(gxA); var gyI = hsum4(gyA); var gzI = hsum4(gzA)
    var sumG = hsum4(sJ)

    template accumF(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let r = sqrt(r2)
        let q = r * c.invH
        let d = T(1) - q
        let d2 = d * d
        phi += c.vol0 * c.cW * (d2 * d2) * (T(1) + T(4) * q)
        let gs = c.cGradW * (d2 * d) * c.vol0
        let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
        gxI += gx; gyI += gy; gzI += gz
        sumG += c.pInvMass[jIdx] * (gx * gx + gy * gy + gz * gz)

    while k < fCnt:
      accumF(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]):
        accumF(c.ffOvIdx[e])

    if c.hasStatic:
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var ks = 0
      var sPhi = splat4(T(0))
      var sgx = splat4(T(0)); var sgy = splat4(T(0)); var sgz = splat4(T(0))
      while ks + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + ks]
        let b1 = c.sbSlab[sBase + ks + 1]
        let b2 = c.sbSlab[sBase + ks + 2]
        let b3 = c.sbSlab[sBase + ks + 3]
        let rx = pxv - set4(c.sbx[b0], c.sbx[b1], c.sbx[b2], c.sbx[b3])
        let ry = pyv - set4(c.sby[b0], c.sby[b1], c.sby[b2], c.sby[b3])
        let rz = pzv - set4(c.sbz[b0], c.sbz[b1], c.sbz[b2], c.sbz[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let q = r * invH4
        let d = max4(zero4, one4 - q)
        let d2 = d * d
        let vb = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3]) * invRho0Ref4
        sPhi = sPhi + cW4 * (d2 * d2) * (one4 + four4 * q) * vb
        let gs = cG4 * (d2 * d) * vb
        sgx = sgx + rx * gs; sgy = sgy + ry * gs; sgz = sgz + rz * gs
        ks += 4
      phi += hsum4(sPhi)
      gxI += hsum4(sgx); gyI += hsum4(sgy); gzI += hsum4(sgz)
      template accumS(bIdx: int32) =
        let rx = pxi - c.sbx[bIdx]; let ry = pyi - c.sby[bIdx]; let rz = pzi - c.sbz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let r = sqrt(r2); let q = r * c.invH; let d = T(1) - q; let d2 = d * d
          let vb = c.sbPsi[bIdx] * c.invRho0Ref
          phi += vb * c.cW * (d2 * d2) * (T(1) + T(4) * q)
          let gs = c.cGradW * (d2 * d) * vb
          gxI += rx * gs; gyI += ry * gs; gzI += rz * gs
      while ks < sCnt:
        accumS(c.sbSlab[sBase + ks]); inc ks
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]):
          accumS(c.sbOvIdx[e])

    sumG += c.pInvMass[i] * (gxI * gxI + gyI * gyI + gzI * gzI)
    c.rho[i] = phi * c.phases[int(c.phaseId[i])].restDensity
    let ci = phi - T(1)
    if ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
    else:
      var dl = -c.omega * (ci + c.alphaTilde * c.lam[i]) / (sumG + c.alphaTilde + c.relaxEps)
      let nl = min(T(0), c.lam[i] + dl)
      dl = nl - c.lam[i]
      c.lam[i] = nl
      c.dLam[i] = dl

proc simdMultiphasePassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdMpPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let invH4 = splat4(c.invH)
  let cG4 = splat4(c.cGradW)
  let vol04 = splat4(c.vol0)
  let invRho0Ref4 = splat4(c.invRho0Ref)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    let li = c.dLam[i]
    let liv = splat4(li)
    var dxA = splat4(T(0)); var dyA = splat4(T(0)); var dzA = splat4(T(0))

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
      let d = max4(zero4, one4 - r * invH4)
      let lj = set4(c.dLam[j0], c.dLam[j1], c.dLam[j2], c.dLam[j3])
      let s = cG4 * (d * d * d) * vol04 * (liv + lj)
      dxA = dxA + rx * s; dyA = dyA + ry * s; dzA = dzA + rz * s
      k += 4

    var dpx = hsum4(dxA); var dpy = hsum4(dyA); var dpz = hsum4(dzA)
    template accumF(jIdx: int32) =
      let dlSum = li + c.dLam[jIdx]
      if dlSum != T(0):
        let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let s = c.cGradW * (d * d * d) * c.vol0 * dlSum
          dpx += rx * s; dpy += ry * s; dpz += rz * s
    while k < fCnt:
      accumF(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]):
        accumF(c.ffOvIdx[e])

    if c.hasStatic and li != T(0):
      var sdx = splat4(T(0)); var sdy = splat4(T(0)); var sdz = splat4(T(0))
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var ks = 0
      while ks + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + ks]
        let b1 = c.sbSlab[sBase + ks + 1]
        let b2 = c.sbSlab[sBase + ks + 2]
        let b3 = c.sbSlab[sBase + ks + 3]
        let rx = pxv - set4(c.sbx[b0], c.sbx[b1], c.sbx[b2], c.sbx[b3])
        let ry = pyv - set4(c.sby[b0], c.sby[b1], c.sby[b2], c.sby[b3])
        let rz = pzv - set4(c.sbz[b0], c.sbz[b1], c.sbz[b2], c.sbz[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let d = max4(zero4, one4 - r * invH4)
        let vb = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3]) * invRho0Ref4
        let s = cG4 * (d * d * d) * vb * liv
        sdx = sdx + rx * s; sdy = sdy + ry * s; sdz = sdz + rz * s
        ks += 4
      dpx += hsum4(sdx); dpy += hsum4(sdy); dpz += hsum4(sdz)
      template accumS(bIdx: int32) =
        let rx = pxi - c.sbx[bIdx]; let ry = pyi - c.sby[bIdx]; let rz = pzi - c.sbz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let s = c.cGradW * (d * d * d) * (c.sbPsi[bIdx] * c.invRho0Ref) * li
          dpx += rx * s; dpy += ry * s; dpz += rz * s
      while ks < sCnt:
        accumS(c.sbSlab[sBase + ks]); inc ks
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]):
          accumS(c.sbOvIdx[e])

    let invMi = c.pInvMass[i]
    c.dpx[i] = dpx * invMi; c.dpy[i] = dpy * invMi; c.dpz[i] = dpz * invMi

proc simdMpApplyDpWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdMpPbfCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    c.px[i] = c.px[i] + c.dpx[i]
    c.py[i] = c.py[i] + c.dpy[i]
    c.pz[i] = c.pz[i] + c.dpz[i]

proc simdMpVortCurlWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdMpPbfCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    var wx = T(0); var wy = T(0); var wz = T(0)
    template accumCurl(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let d = T(1) - sqrt(r2) * c.invH
        let gs = c.cGradW * (d * d * d) * c.vol0
        let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
        let dvx = c.vx[jIdx] - vxi; let dvy = c.vy[jIdx] - vyi; let dvz = c.vz[jIdx] - vzi
        wx += dvy * gz - dvz * gy
        wy += dvz * gx - dvx * gz
        wz += dvx * gy - dvy * gx
    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    for k in 0 ..< fCnt: accumCurl(c.ffSlab[fBase + k])
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumCurl(c.ffOvIdx[e])
    c.vortX[i] = wx; c.vortY[i] = wy; c.vortZ[i] = wz
    c.vortMag[i] = sqrt(wx * wx + wy * wy + wz * wz)

proc simdMpVortXsphCohesionWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  ## Cleary (1998) harmonic-mean momentum-conserving multiphase XSPH +
  ## Akinci (2013) central symmetric inter-phase cohesion + per-phase vorticity confinement.
  let c = cast[ptr SimdMpPbfCtx[T]](rawCtx)
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)
  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    let pi = int(c.phaseId[i])
    let mi = c.pMass[i]
    let phI = c.phases[pi]
    let ci = phI.xsphViscosity
    let vortEpsI = phI.vorticityEps
    let phiI = max(c.rho[i] / phI.restDensity, T(0.5))
    var dvx = T(0); var dvy = T(0); var dvz = T(0)
    var ex = T(0); var ey = T(0); var ez = T(0)

    template accumNbr(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let r = sqrt(r2)
        let q = r * c.invH
        let d = T(1) - q
        let d2 = d * d
        let pj = int(c.phaseId[jIdx])
        let mj = c.pMass[jIdx]
        if ci > T(0):
          let phJ = c.phases[pj]
          let cj = phJ.xsphViscosity
          if cj > T(0):
            let cIJ = (T(2) * ci * cj) / (ci + cj)
            let phiJ = max(c.rho[jIdx] / phJ.restDensity, T(0.5))
            let w = c.cW * (d2 * d2) * (T(1) + T(4) * q)
            let s = cIJ * (T(2) * mj / (mi + mj)) * (T(2) * c.vol0 / (phiI + phiJ)) * w
            dvx += (c.vx[jIdx] - vxi) * s
            dvy += (c.vy[jIdx] - vyi) * s
            dvz += (c.vz[jIdx] - vzi) * s
        if c.hasCohesion and r > c.normEps:
          let gam = c.cohesionMat[pi * c.nPhases + pj]
          if gam != T(0):
            let cVal = evalCohesionC(r, c.h)
            if cVal != T(0):
              let scale = -gam * mj * cVal * c.subDt / r
              dvx += rx * scale; dvy += ry * scale; dvz += rz * scale
        if vortEpsI > T(0):
          let gs = c.cGradW * (d2 * d) * c.vortMag[jIdx] * c.vol0
          ex += rx * gs; ey += ry * gs; ez += rz * gs

    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    for k in 0 ..< fCnt: accumNbr(c.ffSlab[fBase + k])
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumNbr(c.ffOvIdx[e])

    var vnx = vxi + dvx
    var vny = vyi + dvy
    var vnz = vzi + dvz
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

# --- Legacy Parallel / Serial CSR XPBD-PBF Worker Passes ---

type
  PbfWorkerCtx[T: SomeFloat] = object
    n: int
    m, invM, rho0, invRho0, wSelf: T
    omega, alphaTilde, relaxEps: T
    subDt, invSubDt, xsphC, vortEps, normEps: T
    kernel: FluidKernel[T]
    pos, pred, vel, dp, vort: ptr UncheckedArray[Vec3[T]]
    lam, dLam, rho, vortMag: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi: ptr UncheckedArray[T]
    # Multiphase CSR fields (Slice 18)
    vol0: T
    pMass, pInvMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    nPhases: int
    cohesionMat: ptr UncheckedArray[T]
    hasCohesion: bool

proc pbfPassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    var rhoI = c.m * c.wSelf
    var gradI = zeroVec3[T]()
    var sumG = T(0)

    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      let r = length(rv)
      rhoI += c.m * evalW(c.kernel, r)
      let g = evalGradW(c.kernel, rv, r) * (c.m * c.invRho0)
      gradI = gradI + g
      sumG += c.invM * lengthSq(g)

    for k in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
      let b = int(c.sbIdx[k])
      let rv = pi - c.sbPos[b]
      let r = length(rv)
      let psiB = c.sbPsi[b]
      rhoI += psiB * evalW(c.kernel, r)
      gradI = gradI + evalGradW(c.kernel, rv, r) * (psiB * c.invRho0)

    sumG += c.invM * lengthSq(gradI)
    c.rho[i] = rhoI

    let ci = rhoI * c.invRho0 - T(1)
    if ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
    else:
      var dl = -c.omega * (ci + c.alphaTilde * c.lam[i]) / (sumG + c.alphaTilde + c.relaxEps)
      let nl = min(T(0), c.lam[i] + dl)
      dl = nl - c.lam[i]
      c.lam[i] = nl
      c.dLam[i] = dl

proc pbfPassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    let li = c.dLam[i]
    var dpi = zeroVec3[T]()

    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      dpi = dpi + evalGradW(c.kernel, rv, length(rv)) * ((li + c.dLam[j]) * c.invRho0)

    if li != T(0):
      for k in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
        let b = int(c.sbIdx[k])
        let rv = pi - c.sbPos[b]
        dpi = dpi + evalGradW(c.kernel, rv, length(rv)) * (li * c.sbPsi[b] * c.invM * c.invRho0)

    c.dp[i] = dpi

proc pbfApplyDpWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    c.pred[i] = c.pred[i] + c.dp[i]

proc pbfVortCurlWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  let vol0 = c.m * c.invRho0
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    let vi = c.vel[i]
    var w = zeroVec3[T]()
    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      let gw = evalGradW(c.kernel, rv, length(rv))
      w = w + cross(c.vel[j] - vi, gw)
    w = w * vol0
    c.vort[i] = w
    c.vortMag[i] = length(w)

proc pbfVortXsphWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  let minRho = c.rho0 * T(0.5)
  let vol0 = c.m * c.invRho0
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    let vi = c.vel[i]
    var eta = zeroVec3[T]()
    var dvXsph = zeroVec3[T]()
    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      let r = length(rv)
      if c.xsphC > T(0):
        let w = evalW(c.kernel, r)
        dvXsph = dvXsph + (c.vel[j] - vi) * (c.m / max(c.rho[j], minRho) * w)
      if c.vortEps > T(0):
        eta = eta + evalGradW(c.kernel, rv, r) * (c.vortMag[j] * vol0)
    var vNew = vi + dvXsph * c.xsphC
    if c.vortEps > T(0):
      let eLen = length(eta)
      if eLen > vortNormEps:
        let nVec = eta * (T(1) / eLen)
        let fVort = cross(nVec, c.vort[i]) * c.vortEps
        vNew = vNew + fVort * c.subDt
    c.dp[i] = vNew


proc pbfMultiphasePassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    var phi = c.vol0 * c.wSelf
    var gradI = zeroVec3[T]()
    var sumG = T(0)

    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      let r = length(rv)
      phi += c.vol0 * evalW(c.kernel, r)
      let g = evalGradW(c.kernel, rv, r) * c.vol0
      gradI = gradI + g
      sumG += c.pInvMass[j] * lengthSq(g)

    for k in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
      let b = int(c.sbIdx[k])
      let rv = pi - c.sbPos[b]
      let r = length(rv)
      let vb = c.sbPsi[b] * c.invRho0
      phi += vb * evalW(c.kernel, r)
      gradI = gradI + evalGradW(c.kernel, rv, r) * vb

    sumG += c.pInvMass[i] * lengthSq(gradI)
    c.rho[i] = phi * c.phases[int(c.phaseId[i])].restDensity

    let ci = phi - T(1)
    if ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
    else:
      var dl = -c.omega * (ci + c.alphaTilde * c.lam[i]) / (sumG + c.alphaTilde + c.relaxEps)
      let nl = min(T(0), c.lam[i] + dl)
      dl = nl - c.lam[i]
      c.lam[i] = nl
      c.dLam[i] = dl

proc pbfMultiphasePassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    let li = c.dLam[i]
    var dpi = zeroVec3[T]()

    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let dlSum = li + c.dLam[j]
      if dlSum != T(0):
        let rv = pi - c.pred[j]
        dpi = dpi + evalGradW(c.kernel, rv, length(rv)) * (c.vol0 * dlSum)

    if li != T(0):
      for k in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
        let b = int(c.sbIdx[k])
        let rv = pi - c.sbPos[b]
        dpi = dpi + evalGradW(c.kernel, rv, length(rv)) * (li * c.sbPsi[b] * c.invRho0)

    c.dp[i] = dpi * c.pInvMass[i]

proc pbfMpVortXsphCohesionWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)
  for i in startIdx ..< endIdx:
    let xi = c.pred[i]
    let vi = c.vel[i]
    let pi = int(c.phaseId[i])
    let mi = c.pMass[i]
    let phI = c.phases[pi]
    let ci = phI.xsphViscosity
    let vortEpsI = phI.vorticityEps
    let phiI = max(c.rho[i] / phI.restDensity, T(0.5))
    var dv = zeroVec3[T]()
    var eta = zeroVec3[T]()

    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = xi - c.pred[j]
      let r = length(rv)
      if r < c.kernel.h:
        let pj = int(c.phaseId[j])
        let mj = c.pMass[j]
        if ci > T(0):
          let phJ = c.phases[pj]
          let cj = phJ.xsphViscosity
          if cj > T(0):
            let cIJ = (T(2) * ci * cj) / (ci + cj)
            let phiJ = max(c.rho[j] / phJ.restDensity, T(0.5))
            let s = cIJ * (T(2) * mj / (mi + mj)) * (T(2) * c.vol0 / (phiI + phiJ)) * evalW(c.kernel, r)
            dv = dv + (c.vel[j] - vi) * s
        if c.hasCohesion and r > c.normEps:
          let gam = c.cohesionMat[pi * c.nPhases + pj]
          if gam != T(0):
            let cVal = evalCohesionC(r, c.kernel.h)
            if cVal != T(0):
              dv = dv + rv * (-gam * mj * cVal * c.subDt / r)
        if vortEpsI > T(0):
          eta = eta + evalGradW(c.kernel, rv, r) * (c.vortMag[j] * c.vol0)

    var vNew = vi + dv
    if vortEpsI > T(0):
      let eLen = length(eta)
      if eLen > vortNormEps:
        vNew = vNew + cross(eta * (T(1) / eLen), c.vort[i]) * (vortEpsI * c.subDt)
    c.dp[i] = vNew

proc solveGaussSeidelIter[T: SomeFloat](f: var PbfFluidSystem[T]; alphaTilde: T) =
  let nf = f.pos.len
  let m = f.particleMass
  let invM = f.invParticleMass
  let invRho0 = T(1) / f.cfg.restDensity
  let wSelf = f.kernel.wZero
  let relaxEps = f.cfg.relaxationEps
  for i in 0 ..< nf:
    let pi = f.scratch.pred[i]
    var rhoI = m * wSelf
    var gradI = zeroVec3[T]()
    var sumG = T(0)

    for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
      let j = int(f.scratch.ffIdx[k])
      let rv = pi - f.scratch.pred[j]
      let r = length(rv)
      rhoI += m * evalW(f.kernel, r)
      let g = evalGradW(f.kernel, rv, r) * (m * invRho0)
      gradI = gradI + g
      sumG += invM * lengthSq(g)

    for k in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
      let b = int(f.scratch.sbIdx[k])
      let rv = pi - f.staticBoundaryPos[b]
      let r = length(rv)
      let psiB = f.staticBoundaryPsi[b]
      rhoI += psiB * evalW(f.kernel, r)
      gradI = gradI + evalGradW(f.kernel, rv, r) * (psiB * invRho0)

    sumG += invM * lengthSq(gradI)
    f.scratch.rho[i] = rhoI

    let ci = rhoI * invRho0 - T(1)
    if ci <= T(0) and f.scratch.lam[i] >= T(0):
      continue
    var dl = -(ci + alphaTilde * f.scratch.lam[i]) / (sumG + alphaTilde + relaxEps)
    let nl = min(T(0), f.scratch.lam[i] + dl)
    dl = nl - f.scratch.lam[i]
    f.scratch.lam[i] = nl
    if dl == T(0):
      continue

    f.scratch.pred[i] = f.scratch.pred[i] + gradI * (invM * dl)
    for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
      let j = int(f.scratch.ffIdx[k])
      let rv = pi - f.scratch.pred[j]
      f.scratch.pred[j] = f.scratch.pred[j] + evalGradW(f.kernel, rv, length(rv)) * (-dl * invRho0)

proc clampPredictedPositions[T: SomeFloat](f: var PbfFluidSystem[T]) {.inline.} =
  if not f.cfg.enableDomainClamp:
    return
  let dMin = f.cfg.domainMin
  let dMax = f.cfg.domainMax
  for i in 0 ..< f.pos.len:
    f.scratch.pred[i] = vec3(
      clamp(f.scratch.pred[i].x, dMin.x, dMax.x),
      clamp(f.scratch.pred[i].y, dMin.y, dMax.y),
      clamp(f.scratch.pred[i].z, dMin.z, dMax.z),
    )

# =============================================================================
# Slice 19: Weiler (2018) Block-Jacobi PCG Viscoplasticity & Macklin Granular
# =============================================================================

type
  RheoPcgCtx[T: SomeFloat] = object
    n: int
    dt, invVol0Dt2, invRho0Ref, sp, h, h2, invH, cGradW, eps2, tenDt: T
    isMultiphase, useSlab, ffHasOv, hasStatic, sbHasOv: bool
    ffMax, sbMax: int32
    kernel: FluidKernel[T]
    mSingle, rho0Single: T
    px, py, pz: ptr UncheckedArray[T]
    vx, vy, vz: ptr UncheckedArray[T]
    inX, inY, inZ: ptr UncheckedArray[T]
    outX, outY, outZ: ptr UncheckedArray[T]
    rho, lam, pMass, vol, muEff, gdot: ptr UncheckedArray[T]
    diagInv: ptr UncheckedArray[SymMat3[T]]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    singleRheo: FluidRheologyDef[T]
    hasThermal, hasDarcy, hasAnisoDarcy: bool
    singleThermVisc: ThermalViscDef[T]
    temp, liquidFrac, darcyAlpha: ptr UncheckedArray[T]
    darcyAlphaTensor: ptr UncheckedArray[SymMat3[T]]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    sbx, sby, sbz, sbPsi: ptr UncheckedArray[T]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    sbOff, sbIdx: ptr UncheckedArray[int32]

func rheoWPrimeOverR[T: SomeFloat](ctx: ptr RheoPcgCtx[T]; r2: T): T {.inline.} =
  if ctx.kernel.kind == fkWendlandC2:
    let q = sqrt(r2) * ctx.invH
    let omq = T(1) - q
    ctx.cGradW * omq * omq * omq
  else:
    let r = sqrt(r2)
    let g = evalGradW(ctx.kernel, vec3(r, T(0), T(0)), r)
    g.x / r

proc rheoStrainMuWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr RheoPcgCtx[T]](rawCtx)
  let h2 = ctx.h2
  for i in startIdx ..< endIdx:
    let mi = if ctx.isMultiphase: ctx.pMass[i] else: ctx.mSingle
    let rho0i = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].restDensity else: ctx.rho0Single
    let rhoi = (if ctx.rho[i] > T(0): max(ctx.rho[i], T(0.25) * rho0i) else: rho0i)
    ctx.vol[i] = mi / rhoi
    let rDef = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].rheology else: ctx.singleRheo
    let xi = ctx.px[i]; let yi = ctx.py[i]; let zi = ctx.pz[i]
    let vxi = ctx.vx[i]; let vyi = ctx.vy[i]; let vzi = ctx.vz[i]
    var l00, l01, l02, l10, l11, l12, l20, l21, l22 = T(0)

    template accGradPos(xj, yj, zj, vxj, vyj, vzj, vj: T) =
      let dx = xi - xj; let dy = yi - yj; let dz = zi - zj
      let r2 = dx * dx + dy * dy + dz * dz
      if r2 < h2 and r2 > T(1e-24):
        let wpr = rheoWPrimeOverR(ctx, r2) * vj
        let gx = wpr * dx; let gy = wpr * dy; let gz = wpr * dz
        let dvx = vxj - vxi; let dvy = vyj - vyi; let dvz = vzj - vzi
        l00 += dvx * gx; l01 += dvx * gy; l02 += dvx * gz
        l10 += dvy * gx; l11 += dvy * gy; l12 += dvy * gz
        l20 += dvz * gx; l21 += dvz * gy; l22 += dvz * gz

    template accFluid(jIdx: int32) =
      let j = int(jIdx)
      let mj = if ctx.isMultiphase: ctx.pMass[j] else: ctx.mSingle
      let rho0j = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].restDensity else: ctx.rho0Single
      let vj = mj / (if ctx.rho[j] > T(0): max(ctx.rho[j], T(0.25) * rho0j) else: rho0j)
      accGradPos(ctx.px[j], ctx.py[j], ctx.pz[j], ctx.vx[j], ctx.vy[j], ctx.vz[j], vj)

    if ctx.useSlab:
      let cnt = int(ctx.ffCnt[i])
      let base = i * int(ctx.ffMax)
      let lim = min(cnt, int(ctx.ffMax))
      for k in 0 ..< lim: accFluid(ctx.ffSlab[base + k])
      if ctx.ffHasOv and cnt > int(ctx.ffMax):
        for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accFluid(ctx.ffOvIdx[e])
    else:
      for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accFluid(ctx.ffIdx[e])

    if ctx.hasStatic and rDef.boundarySlip > T(0):
      let slip = rDef.boundarySlip
      template accWall(bIdx: int32) =
        let b = int(bIdx)
        let vb = ctx.sbPsi[b] * ctx.invRho0Ref * slip
        accGradPos(ctx.sbx[b], ctx.sby[b], ctx.sbz[b], T(0), T(0), T(0), vb)
      if ctx.useSlab:
        let scnt = int(ctx.sbCnt[i])
        let sbase = i * int(ctx.sbMax)
        let slim = min(scnt, int(ctx.sbMax))
        for k in 0 ..< slim: accWall(ctx.sbSlab[sbase + k])
        if ctx.sbHasOv and scnt > int(ctx.sbMax):
          for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): accWall(ctx.sbOvIdx[e])
      else:
        for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): accWall(ctx.sbIdx[e])

    let gdot = evalStrainRateInvariant(l00, l01, l02, l10, l11, l12, l20, l21, l22)
    ctx.gdot[i] = gdot
    let pI = -ctx.lam[i] * ctx.invVol0Dt2
    var mu = evalEffectiveViscosity(rDef, gdot, pI, rho0i, ctx.sp)
    if ctx.hasThermal:
      let tv = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].thermalVisc else: ctx.singleThermVisc
      if tv.kind != tvkNone:
        let (muT, extraY) = evalThermalViscosity(tv, ctx.temp[i], ctx.liquidFrac[i])
        let regM = if rDef.regM > T(0): rDef.regM else: T(100.0)
        let yMu = if extraY > T(0): extraY * papFactor(regM, gdot) else: T(0)
        if rDef.kind == rkNone:
          mu = clamp(muT + yMu, max(T(0), tv.muMin), max(max(T(0), tv.muMin), tv.muMax))
        else:
          let hi = max(rDef.muMax, tv.muMax)
          mu = clamp(mu + muT + yMu, max(T(0), rDef.muMin), max(max(T(0), rDef.muMin), hi))
    ctx.muEff[i] = mu

proc rheoDiagWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr RheoPcgCtx[T]](rawCtx)
  let h2 = ctx.h2; let eps2 = ctx.eps2; let tenDt = ctx.tenDt
  for i in startIdx ..< endIdx:
    let mi = if ctx.isMultiphase: ctx.pMass[i] else: ctx.mSingle
    let vi = ctx.vol[i]; let mui = ctx.muEff[i]
    let xi = ctx.px[i]; let yi = ctx.py[i]; let zi = ctx.pz[i]
    let mDiag = if ctx.hasDarcy: mi * (T(1) + ctx.dt * ctx.darcyAlpha[i]) else: mi
    var a00 = mDiag; var a01 = T(0); var a02 = T(0)
    var a11 = mDiag; var a12 = T(0); var a22 = mDiag
    if ctx.hasAnisoDarcy:
      let ad = ctx.darcyAlphaTensor[i]
      let mDt = mi * ctx.dt
      a00 += mDt * ad.xx; a01 += mDt * ad.xy; a02 += mDt * ad.xz
      a11 += mDt * ad.yy; a12 += mDt * ad.yz; a22 += mDt * ad.zz

    if mui > T(0):
      template accPair(xj, yj, zj, vj, muPair: T) =
        let dx = xi - xj; let dy = yi - yj; let dz = zi - zj
        let r2 = dx * dx + dy * dy + dz * dz
        if r2 < h2 and r2 > T(1e-24):
          let c = tenDt * vi * vj * muPair * (-rheoWPrimeOverR(ctx, r2)) / (r2 + eps2)
          a00 += c * dx * dx; a01 += c * dx * dy; a02 += c * dx * dz
          a11 += c * dy * dy; a12 += c * dy * dz; a22 += c * dz * dz

      template accFluid(jIdx: int32) =
        let j = int(jIdx)
        let muj = ctx.muEff[j]
        let sMu = mui + muj
        if sMu > T(1e-24) and muj > T(0):
          let muij = (T(2) * mui * muj) / sMu
          accPair(ctx.px[j], ctx.py[j], ctx.pz[j], ctx.vol[j], muij)

      if ctx.useSlab:
        let cnt = int(ctx.ffCnt[i])
        let base = i * int(ctx.ffMax)
        let lim = min(cnt, int(ctx.ffMax))
        for k in 0 ..< lim: accFluid(ctx.ffSlab[base + k])
        if ctx.ffHasOv and cnt > int(ctx.ffMax):
          for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accFluid(ctx.ffOvIdx[e])
      else:
        for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accFluid(ctx.ffIdx[e])

      if ctx.hasStatic:
        let rDef = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].rheology else: ctx.singleRheo
        let muWall = mui * rDef.boundarySlip
        if muWall > T(0):
          template accWall(bIdx: int32) =
            let b = int(bIdx)
            let vb = ctx.sbPsi[b] * ctx.invRho0Ref
            accPair(ctx.sbx[b], ctx.sby[b], ctx.sbz[b], vb, muWall)
          if ctx.useSlab:
            let scnt = int(ctx.sbCnt[i])
            let sbase = i * int(ctx.sbMax)
            let slim = min(scnt, int(ctx.sbMax))
            for k in 0 ..< slim: accWall(ctx.sbSlab[sbase + k])
            if ctx.sbHasOv and scnt > int(ctx.sbMax):
              for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): accWall(ctx.sbOvIdx[e])
          else:
            for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): accWall(ctx.sbIdx[e])

    ctx.diagInv[i] = invertSymMat3(SymMat3[T](xx: a00, xy: a01, xz: a02, yy: a11, yz: a12, zz: a22))

proc rheoSpmvWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr RheoPcgCtx[T]](rawCtx)
  let h2 = ctx.h2; let eps2 = ctx.eps2; let tenDt = ctx.tenDt
  for i in startIdx ..< endIdx:
    let mi = if ctx.isMultiphase: ctx.pMass[i] else: ctx.mSingle
    let vi = ctx.vol[i]; let mui = ctx.muEff[i]
    let xi = ctx.px[i]; let yi = ctx.py[i]; let zi = ctx.pz[i]
    let uxi = ctx.inX[i]; let uyi = ctx.inY[i]; let uzi = ctx.inZ[i]
    let mDiag = if ctx.hasDarcy: mi * (T(1) + ctx.dt * ctx.darcyAlpha[i]) else: mi
    var ax = mDiag * uxi; var ay = mDiag * uyi; var az = mDiag * uzi
    if ctx.hasAnisoDarcy:
      let ad = ctx.darcyAlphaTensor[i]
      let mDt = mi * ctx.dt
      let (tx, ty, tz) = mulSymMat3Vec3(ad, uxi, uyi, uzi)
      ax += mDt * tx; ay += mDt * ty; az += mDt * tz

    if mui > T(0):
      template accPair(xj, yj, zj, uxj, uyj, uzj, vj, muPair: T) =
        let dx = xi - xj; let dy = yi - yj; let dz = zi - zj
        let r2 = dx * dx + dy * dy + dz * dz
        if r2 < h2 and r2 > T(1e-24):
          let c = tenDt * vi * vj * muPair * (-rheoWPrimeOverR(ctx, r2)) / (r2 + eps2)
          let duDotX = (uxi - uxj) * dx + (uyi - uyj) * dy + (uzi - uzj) * dz
          let s = c * duDotX
          ax += s * dx; ay += s * dy; az += s * dz

      template accFluid(jIdx: int32) =
        let j = int(jIdx)
        let muj = ctx.muEff[j]
        let sMu = mui + muj
        if sMu > T(1e-24) and muj > T(0):
          let muij = (T(2) * mui * muj) / sMu
          accPair(ctx.px[j], ctx.py[j], ctx.pz[j], ctx.inX[j], ctx.inY[j], ctx.inZ[j], ctx.vol[j], muij)

      if ctx.useSlab:
        let cnt = int(ctx.ffCnt[i])
        let base = i * int(ctx.ffMax)
        let lim = min(cnt, int(ctx.ffMax))
        var k = 0
        if ctx.kernel.kind == fkWendlandC2:
          let vXi = splat4(xi); let vYi = splat4(yi); let vZi = splat4(zi)
          let vUxi = splat4(uxi); let vUyi = splat4(uyi); let vUzi = splat4(uzi)
          let vH2 = splat4(h2); let vInvH = splat4(ctx.invH); let vNegCGradW = splat4(-ctx.cGradW)
          let vEps2 = splat4(eps2); let vMui = splat4(mui); let vTwo = splat4(T(2))
          let vOne = splat4(T(1)); let vZero = splat4(T(0)); let vTenDtVi = splat4(tenDt * vi)
          let vMinR2 = splat4(T(1e-24))
          while k + 3 < lim:
            let j0 = int(ctx.ffSlab[base + k]); let j1 = int(ctx.ffSlab[base + k + 1])
            let j2 = int(ctx.ffSlab[base + k + 2]); let j3 = int(ctx.ffSlab[base + k + 3])
            let dx4 = vXi - set4(ctx.px[j0], ctx.px[j1], ctx.px[j2], ctx.px[j3])
            let dy4 = vYi - set4(ctx.py[j0], ctx.py[j1], ctx.py[j2], ctx.py[j3])
            let dz4 = vZi - set4(ctx.pz[j0], ctx.pz[j1], ctx.pz[j2], ctx.pz[j3])
            let r24 = dx4 * dx4 + dy4 * dy4 + dz4 * dz4
            let mask = and4(cmpLt4(r24, vH2), cmpGt4(r24, vMinR2))
            let r4 = sqrt4(select4(mask, r24, vOne))
            let omq = vOne - r4 * vInvH
            let negWpr = vNegCGradW * omq * omq * omq
            let muj4 = set4(ctx.muEff[j0], ctx.muEff[j1], ctx.muEff[j2], ctx.muEff[j3])
            let sumMu = vMui + muj4
            let safeSum = select4(cmpGt4(sumMu, vMinR2), sumMu, vOne)
            let muij4 = select4(and4(cmpGt4(sumMu, vMinR2), cmpGt4(muj4, vZero)), (vTwo * vMui * muj4) / safeSum, vZero)
            let vj4 = set4(ctx.vol[j0], ctx.vol[j1], ctx.vol[j2], ctx.vol[j3])
            let c4 = select4(mask, vTenDtVi * vj4 * muij4 * negWpr / (r24 + vEps2), vZero)
            let dux = vUxi - set4(ctx.inX[j0], ctx.inX[j1], ctx.inX[j2], ctx.inX[j3])
            let duy = vUyi - set4(ctx.inY[j0], ctx.inY[j1], ctx.inY[j2], ctx.inY[j3])
            let duz = vUzi - set4(ctx.inZ[j0], ctx.inZ[j1], ctx.inZ[j2], ctx.inZ[j3])
            let s4 = c4 * (dux * dx4 + duy * dy4 + duz * dz4)
            ax += hsum4(s4 * dx4); ay += hsum4(s4 * dy4); az += hsum4(s4 * dz4)
            k += 4
        while k < lim:
          accFluid(ctx.ffSlab[base + k])
          inc k
        if ctx.ffHasOv and cnt > int(ctx.ffMax):
          for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accFluid(ctx.ffOvIdx[e])
      else:
        for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accFluid(ctx.ffIdx[e])

      if ctx.hasStatic:
        let rDef = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].rheology else: ctx.singleRheo
        let muWall = mui * rDef.boundarySlip
        if muWall > T(0):
          template accWall(bIdx: int32) =
            let b = int(bIdx)
            let vb = ctx.sbPsi[b] * ctx.invRho0Ref
            accPair(ctx.sbx[b], ctx.sby[b], ctx.sbz[b], T(0), T(0), T(0), vb, muWall)
          if ctx.useSlab:
            let scnt = int(ctx.sbCnt[i])
            let sbase = i * int(ctx.sbMax)
            let slim = min(scnt, int(ctx.sbMax))
            for k in 0 ..< slim: accWall(ctx.sbSlab[sbase + k])
            if ctx.sbHasOv and scnt > int(ctx.sbMax):
              for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): accWall(ctx.sbOvIdx[e])
          else:
            for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): accWall(ctx.sbIdx[e])

    ctx.outX[i] = ax; ctx.outY[i] = ay; ctx.outZ[i] = az

type
  RheoDotCtx[T: SomeFloat] = object
    n: int
    ax, ay, az, bx, by, bz, chunks: ptr UncheckedArray[T]

proc rheoDotChunkWorker[T: SomeFloat](startChunk, endChunk: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr RheoDotCtx[T]](rawCtx)
  for c in startChunk ..< endChunk:
    let s = c shl 6
    let e = min(s + 64, ctx.n)
    var acc = T(0)
    for i in s ..< e:
      acc += ctx.ax[i] * ctx.bx[i] + ctx.ay[i] * ctx.by[i] + ctx.az[i] * ctx.bz[i]
    ctx.chunks[c] = acc

proc rheoDetDot[T: SomeFloat](
  ax, ay, az, bx, by, bz, chunks: var seq[T]; n: int; pool: ptr ForkJoinPool
): T =
  let nc = (n + 63) div 64
  var dctx = RheoDotCtx[T](
    n: n,
    ax: cast[ptr UncheckedArray[T]](addr ax[0]),
    ay: cast[ptr UncheckedArray[T]](addr ay[0]),
    az: cast[ptr UncheckedArray[T]](addr az[0]),
    bx: cast[ptr UncheckedArray[T]](addr bx[0]),
    by: cast[ptr UncheckedArray[T]](addr by[0]),
    bz: cast[ptr UncheckedArray[T]](addr bz[0]),
    chunks: cast[ptr UncheckedArray[T]](addr chunks[0]),
  )
  if pool != nil and nc > 1:
    pool[].parallelFor(nc, 1, rheoDotChunkWorker[T], addr dctx)
  else:
    rheoDotChunkWorker[T](0, nc, addr dctx)
  var sum = T(0)
  for c in 0 ..< nc:
    sum += chunks[c]
  sum

proc updateDarcyAlpha*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  ## Updates per-particle Darcy drag coefficient alpha_D (1/s) and optional 3x3 SPD
  ## anisotropic tensor darcyAlphaTensor using physical phase rest density rho0Rest.
  let nf = f.pos.len
  if nf == 0 or not f.hasActiveDarcy():
    return
  let hasAniso = f.hasActiveAnisoDarcy()
  if f.scratch.darcyAlpha.len < nf or (hasAniso and f.scratch.darcyAlphaTensor.len < nf):
    f.ensureDarcyScratch(nf)
  let hasFl = f.liquidFrac.len == nf
  for i in 0 ..< nf:
    let dDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].darcy else: f.cfg.darcy
    let rho0Rest = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
    case dDef.kind
    of dpkNone:
      f.scratch.darcyAlpha[i] = T(0)
      if hasAniso: f.scratch.darcyAlphaTensor[i] = SymMat3[T]()
    of dpkMushyCarmanKozeny:
      let tDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
      if tDef.latentHeat > T(0) and hasFl:
        f.scratch.darcyAlpha[i] = evalCarmanKozenyAlpha(dDef, f.liquidFrac[i], rho0Rest)
      else:
        f.scratch.darcyAlpha[i] = T(0)
      if hasAniso: f.scratch.darcyAlphaTensor[i] = SymMat3[T]()
    of dpkConstantPorous:
      let rDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].rheology else: f.cfg.rheology
      let muF = if rDef.viscosity > T(0): rDef.viscosity else: rDef.muMin
      let (aD, _) = evalConstantPorousCoeffs(dDef, muF, rho0Rest)
      f.scratch.darcyAlpha[i] = aD
      if hasAniso: f.scratch.darcyAlphaTensor[i] = SymMat3[T]()
    of dpkAnisotropicPorous:
      f.scratch.darcyAlpha[i] = T(0)
      let rDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].rheology else: f.cfg.rheology
      let muF = if rDef.viscosity > T(0): rDef.viscosity elif rDef.muMin > T(0): rDef.muMin else: T(1e-3)
      let k1 = if dDef.permPrincipal.x > T(0): dDef.permPrincipal.x else: dDef.permeability
      let k2 = if dDef.permPrincipal.y > T(0): dDef.permPrincipal.y else: dDef.permeability
      let k3 = if dDef.permPrincipal.z > T(0): dDef.permPrincipal.z else: dDef.permeability
      if muF > T(0) and rho0Rest > T(0) and k1 > T(0) and k2 > T(0) and k3 > T(0):
        let muOverRho = muF / rho0Rest
        f.scratch.darcyAlphaTensor[i] = symMat3FromPrincipal(
          dDef.permOrientation, muOverRho / k1, muOverRho / k2, muOverRho / k3
        )
      else:
        f.scratch.darcyAlphaTensor[i] = SymMat3[T]()

proc applyRheologyImplicitPcg*[T: SomeFloat](
  f: var PbfFluidSystem[T]; subDt: T; useSlab: bool; pool: ptr ForkJoinPool
): int =
  ## Runs matrix-free Weiler et al. (2018) 3x3 Block-Jacobi PCG implicit viscoplasticity
  ## with monolithic Darcy-Brinkman diagonal (+m_i*dt*alpha_D) over ContigSlab+Simd4 or CSR.
  ## When only Darcy is active (no rheology), reduces directly to the exact Citardauq update.
  let nf = f.pos.len
  if nf == 0 or subDt <= T(0) or not f.hasActiveImplicitVelocitySolve():
    return 0
  let hasDarcy = f.hasActiveDarcy()
  let hasAnisoDarcy = f.hasActiveAnisoDarcy()
  if hasDarcy:
    f.updateDarcyAlpha()
  if not f.hasActiveRheology():
    # Darcy-only path: diagonal / 3x3-block reduces directly to Citardauq or Knupp-Lage update
    let wEye = SymMat3[T](xx: T(1), yy: T(1), zz: T(1))
    for i in 0 ..< nf:
      let dDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].darcy else: f.cfg.darcy
      if dDef.kind == dpkAnisotropicPorous:
        let rho0Rest = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
        let rDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].rheology else: f.cfg.rheology
        let muF = if rDef.viscosity > T(0): rDef.viscosity elif rDef.muMin > T(0): rDef.muMin else: T(1e-3)
        let k1 = if dDef.permPrincipal.x > T(0): dDef.permPrincipal.x else: dDef.permeability
        let k2 = if dDef.permPrincipal.y > T(0): dDef.permPrincipal.y else: dDef.permeability
        let k3 = if dDef.permPrincipal.z > T(0): dDef.permPrincipal.z else: dDef.permeability
        if rho0Rest > T(0) and k1 > T(0) and k2 > T(0) and k3 > T(0):
          let sol = solveAnisoDarcyForchheimerPrincipal(
            f.vel[i], wEye, subDt, dDef.permOrientation,
            k1, k2, k3, muF / rho0Rest, max(T(0), dDef.forchheimer)
          )
          f.vel[i] = sol.u1
          if useSlab:
            f.scratch.velX[i] = f.vel[i].x
            f.scratch.velY[i] = f.vel[i].y
            f.scratch.velZ[i] = f.vel[i].z
      else:
        let alphaD = f.scratch.darcyAlpha[i]
        var betaF = T(0)
        if dDef.kind == dpkConstantPorous and dDef.permeability > T(0) and dDef.forchheimer > T(0):
          betaF = dDef.forchheimer / sqrt(dDef.permeability)
        if alphaD > T(0) or betaF > T(0):
          f.vel[i] = solveImplicitDarcyForchheimer(f.vel[i], subDt, alphaD, betaF, T(1))
          if useSlab:
            f.scratch.velX[i] = f.vel[i].x
            f.scratch.velY[i] = f.vel[i].y
            f.scratch.velZ[i] = f.vel[i].z
    return 1
  let nc = (nf + 63) div 64
  if f.scratch.rheoGdot.len < nf or f.scratch.pcgChunkSums.len < nc:
    f.ensureRheologyScratch(nf)

  # Trap 5: always pack predX/Y/Z and pcgVx/Vy/Vz from f.pos / f.vel
  for i in 0 ..< nf:
    f.scratch.predX[i] = f.pos[i].x
    f.scratch.predY[i] = f.pos[i].y
    f.scratch.predZ[i] = f.pos[i].z
    let vxi = f.vel[i].x; let vyi = f.vel[i].y; let vzi = f.vel[i].z
    f.scratch.pcgVx[i] = vxi; f.scratch.pcgVy[i] = vyi; f.scratch.pcgVz[i] = vzi
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    f.scratch.pcgBx[i] = mi * vxi
    f.scratch.pcgBy[i] = mi * vyi
    f.scratch.pcgBz[i] = mi * vzi

  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  let hasStatic = f.staticBoundaryPos.len > 0
  var ctx = RheoPcgCtx[T](
    n: nf, dt: subDt,
    invVol0Dt2: T(1) / (vol0 * subDt * subDt),
    invRho0Ref: T(1) / f.cfg.restDensity,
    sp: sp, h: f.kernel.h, h2: f.kernel.h2, invH: f.kernel.invH,
    cGradW: f.kernel.cGradW, eps2: T(0.01) * f.kernel.h2, tenDt: T(10) * subDt,
    isMultiphase: f.isMultiphase, useSlab: useSlab,
    ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
    hasStatic: hasStatic,
    sbHasOv: useSlab and hasStatic and f.scratch.sbSlab.hasOverflow,
    ffMax: f.scratch.ffSlab.maxSlab,
    sbMax: f.scratch.sbSlab.maxSlab,
    kernel: f.kernel,
    mSingle: f.particleMass, rho0Single: f.cfg.restDensity,
    px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
    py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
    pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
    vx: cast[ptr UncheckedArray[T]](addr f.scratch.pcgVx[0]),
    vy: cast[ptr UncheckedArray[T]](addr f.scratch.pcgVy[0]),
    vz: cast[ptr UncheckedArray[T]](addr f.scratch.pcgVz[0]),
    rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
    pMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    vol: cast[ptr UncheckedArray[T]](addr f.scratch.rheoVol[0]),
    muEff: cast[ptr UncheckedArray[T]](addr f.scratch.rheoMuEff[0]),
    gdot: cast[ptr UncheckedArray[T]](addr f.scratch.rheoGdot[0]),
    diagInv: cast[ptr UncheckedArray[SymMat3[T]]](addr f.scratch.rheoDiagInv[0]),
    phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if f.isMultiphase and f.phases.len > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    singleRheo: f.cfg.rheology,
    hasThermal: f.temp.len == nf and f.liquidFrac.len == nf,
    hasDarcy: hasDarcy,
    hasAnisoDarcy: hasAnisoDarcy,
    singleThermVisc: f.cfg.thermalVisc,
    temp: if f.temp.len == nf: cast[ptr UncheckedArray[T]](addr f.temp[0]) else: nil,
    liquidFrac: if f.liquidFrac.len == nf: cast[ptr UncheckedArray[T]](addr f.liquidFrac[0]) else: nil,
    darcyAlpha: if hasDarcy: cast[ptr UncheckedArray[T]](addr f.scratch.darcyAlpha[0]) else: nil,
    darcyAlphaTensor: if hasAnisoDarcy: cast[ptr UncheckedArray[SymMat3[T]]](addr f.scratch.darcyAlphaTensor[0]) else: nil,
    ffCnt: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]) else: nil,
    ffSlab: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]) else: nil,
    ffOvOff: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]) else: nil,
    ffOvIdx: if useSlab and f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    ffOff: if not useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
    ffIdx: if not useSlab and f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
    sbx: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
    sby: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
    sbz: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
    sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
    sbCnt: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
    sbSlab: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
    sbOvOff: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
    sbOvIdx: if useSlab and hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
    sbOff: if (not useSlab) and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]) else: nil,
    sbIdx: if (not useSlab) and hasStatic and f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
  )

  if pool != nil:
    pool[].parallelFor(nf, 32, rheoStrainMuWorker[T], addr ctx)
    pool[].parallelFor(nf, 32, rheoDiagWorker[T], addr ctx)
  else:
    rheoStrainMuWorker[T](0, nf, addr ctx)
    rheoDiagWorker[T](0, nf, addr ctx)

  # r = b - A * v
  ctx.inX = cast[ptr UncheckedArray[T]](addr f.scratch.pcgVx[0])
  ctx.inY = cast[ptr UncheckedArray[T]](addr f.scratch.pcgVy[0])
  ctx.inZ = cast[ptr UncheckedArray[T]](addr f.scratch.pcgVz[0])
  ctx.outX = cast[ptr UncheckedArray[T]](addr f.scratch.pcgApx[0])
  ctx.outY = cast[ptr UncheckedArray[T]](addr f.scratch.pcgApy[0])
  ctx.outZ = cast[ptr UncheckedArray[T]](addr f.scratch.pcgApz[0])
  if pool != nil: pool[].parallelFor(nf, 32, rheoSpmvWorker[T], addr ctx)
  else: rheoSpmvWorker[T](0, nf, addr ctx)

  for i in 0 ..< nf:
    let rx = f.scratch.pcgBx[i] - f.scratch.pcgApx[i]
    let ry = f.scratch.pcgBy[i] - f.scratch.pcgApy[i]
    let rz = f.scratch.pcgBz[i] - f.scratch.pcgApz[i]
    f.scratch.pcgRx[i] = rx; f.scratch.pcgRy[i] = ry; f.scratch.pcgRz[i] = rz
    let z = mulSymMat3Vec3(f.scratch.rheoDiagInv[i], rx, ry, rz)
    f.scratch.pcgZx[i] = z.x; f.scratch.pcgZy[i] = z.y; f.scratch.pcgZz[i] = z.z
    f.scratch.pcgPx[i] = z.x; f.scratch.pcgPy[i] = z.y; f.scratch.pcgPz[i] = z.z

  let bNorm2 = rheoDetDot(
    f.scratch.pcgBx, f.scratch.pcgBy, f.scratch.pcgBz,
    f.scratch.pcgBx, f.scratch.pcgBy, f.scratch.pcgBz,
    f.scratch.pcgChunkSums, nf, pool
  )
  let rNorm2Init = rheoDetDot(
    f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz,
    f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz,
    f.scratch.pcgChunkSums, nf, pool
  )
  let tol = if f.cfg.rheologyTol > T(0): f.cfg.rheologyTol else: (when T is float32: T(1e-5) else: T(1e-9))
  let tol2 = tol * tol * max(bNorm2, T(1e-24))
  if rNorm2Init <= tol2:
    return 0

  let maxIters = max(1, f.cfg.rheologyMaxIters)
  var rzOld = rheoDetDot(
    f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz,
    f.scratch.pcgZx, f.scratch.pcgZy, f.scratch.pcgZz,
    f.scratch.pcgChunkSums, nf, pool
  )
  var iters = 0
  ctx.inX = cast[ptr UncheckedArray[T]](addr f.scratch.pcgPx[0])
  ctx.inY = cast[ptr UncheckedArray[T]](addr f.scratch.pcgPy[0])
  ctx.inZ = cast[ptr UncheckedArray[T]](addr f.scratch.pcgPz[0])
  for it in 1 .. maxIters:
    iters = it
    if pool != nil: pool[].parallelFor(nf, 32, rheoSpmvWorker[T], addr ctx)
    else: rheoSpmvWorker[T](0, nf, addr ctx)
    let pAp = rheoDetDot(
      f.scratch.pcgPx, f.scratch.pcgPy, f.scratch.pcgPz,
      f.scratch.pcgApx, f.scratch.pcgApy, f.scratch.pcgApz,
      f.scratch.pcgChunkSums, nf, pool
    )
    if pAp <= T(1e-30): break
    let alpha = rzOld / pAp
    for i in 0 ..< nf:
      f.scratch.pcgVx[i] += alpha * f.scratch.pcgPx[i]
      f.scratch.pcgVy[i] += alpha * f.scratch.pcgPy[i]
      f.scratch.pcgVz[i] += alpha * f.scratch.pcgPz[i]
      f.scratch.pcgRx[i] -= alpha * f.scratch.pcgApx[i]
      f.scratch.pcgRy[i] -= alpha * f.scratch.pcgApy[i]
      f.scratch.pcgRz[i] -= alpha * f.scratch.pcgApz[i]
    let r2 = rheoDetDot(
      f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz,
      f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz,
      f.scratch.pcgChunkSums, nf, pool
    )
    if r2 <= tol2: break
    for i in 0 ..< nf:
      let z = mulSymMat3Vec3(f.scratch.rheoDiagInv[i], f.scratch.pcgRx[i], f.scratch.pcgRy[i], f.scratch.pcgRz[i])
      f.scratch.pcgZx[i] = z.x; f.scratch.pcgZy[i] = z.y; f.scratch.pcgZz[i] = z.z
    let rzNew = rheoDetDot(
      f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz,
      f.scratch.pcgZx, f.scratch.pcgZy, f.scratch.pcgZz,
      f.scratch.pcgChunkSums, nf, pool
    )
    let beta = rzNew / max(rzOld, T(1e-30))
    for i in 0 ..< nf:
      f.scratch.pcgPx[i] = f.scratch.pcgZx[i] + beta * f.scratch.pcgPx[i]
      f.scratch.pcgPy[i] = f.scratch.pcgZy[i] + beta * f.scratch.pcgPy[i]
      f.scratch.pcgPz[i] = f.scratch.pcgZz[i] + beta * f.scratch.pcgPz[i]
    rzOld = rzNew

  for i in 0 ..< nf:
    f.vel[i] = vec3(f.scratch.pcgVx[i], f.scratch.pcgVy[i], f.scratch.pcgVz[i])
  iters


proc evalFluidRheologyMu*[T: SomeFloat](
  f: var PbfFluidSystem[T]; subDt: T; useSlab: bool; pool: ptr ForkJoinPool
) =
  ## Evaluates per-particle volume `f.scratch.rheoVol`, strain rate `rheoGdot`,
  ## and effective viscosity `rheoMuEff` (including thermal/mushy viscosity when active).
  ## Used by monolithic fluid-solid viscous PCG in `multiphysics_world.nim`.
  let nf = f.pos.len
  if nf == 0 or subDt <= T(0): return
  let nc = (nf + 63) div 64
  if f.scratch.rheoGdot.len < nf or f.scratch.pcgChunkSums.len < nc:
    f.ensureRheologyScratch(nf)
  for i in 0 ..< nf:
    f.scratch.predX[i] = f.pos[i].x
    f.scratch.predY[i] = f.pos[i].y
    f.scratch.predZ[i] = f.pos[i].z
    f.scratch.pcgVx[i] = f.vel[i].x
    f.scratch.pcgVy[i] = f.vel[i].y
    f.scratch.pcgVz[i] = f.vel[i].z
  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  let hasStatic = f.staticBoundaryPos.len > 0
  var ctx = RheoPcgCtx[T](
    n: nf, dt: subDt,
    invVol0Dt2: T(1) / (vol0 * subDt * subDt),
    invRho0Ref: T(1) / f.cfg.restDensity,
    sp: sp, h: f.kernel.h, h2: f.kernel.h2, invH: f.kernel.invH,
    cGradW: f.kernel.cGradW, eps2: T(0.01) * f.kernel.h2, tenDt: T(10) * subDt,
    isMultiphase: f.isMultiphase, useSlab: useSlab,
    ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
    hasStatic: hasStatic,
    sbHasOv: useSlab and hasStatic and f.scratch.sbSlab.hasOverflow,
    ffMax: f.scratch.ffSlab.maxSlab,
    sbMax: f.scratch.sbSlab.maxSlab,
    kernel: f.kernel,
    mSingle: f.particleMass, rho0Single: f.cfg.restDensity,
    px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
    py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
    pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
    vx: cast[ptr UncheckedArray[T]](addr f.scratch.pcgVx[0]),
    vy: cast[ptr UncheckedArray[T]](addr f.scratch.pcgVy[0]),
    vz: cast[ptr UncheckedArray[T]](addr f.scratch.pcgVz[0]),
    rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
    pMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    vol: cast[ptr UncheckedArray[T]](addr f.scratch.rheoVol[0]),
    muEff: cast[ptr UncheckedArray[T]](addr f.scratch.rheoMuEff[0]),
    gdot: cast[ptr UncheckedArray[T]](addr f.scratch.rheoGdot[0]),
    diagInv: cast[ptr UncheckedArray[SymMat3[T]]](addr f.scratch.rheoDiagInv[0]),
    phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if f.isMultiphase and f.phases.len > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    singleRheo: f.cfg.rheology,
    hasThermal: f.temp.len == nf and f.liquidFrac.len == nf,
    singleThermVisc: f.cfg.thermalVisc,
    temp: if f.temp.len == nf: cast[ptr UncheckedArray[T]](addr f.temp[0]) else: nil,
    liquidFrac: if f.liquidFrac.len == nf: cast[ptr UncheckedArray[T]](addr f.liquidFrac[0]) else: nil,
    ffCnt: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]) else: nil,
    ffSlab: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]) else: nil,
    ffOvOff: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]) else: nil,
    ffOvIdx: if useSlab and f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    ffOff: if not useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
    ffIdx: if not useSlab and f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
    sbx: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
    sby: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
    sbz: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
    sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
    sbCnt: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
    sbSlab: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
    sbOvOff: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
    sbOvIdx: if useSlab and hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
    sbOff: if (not useSlab) and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]) else: nil,
    sbIdx: if (not useSlab) and hasStatic and f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
  )
  if pool != nil:
    pool[].parallelFor(nf, 32, rheoStrainMuWorker[T], addr ctx)
  else:
    rheoStrainMuWorker[T](0, nf, addr ctx)

# ============================================================================
# Cleary-Monaghan (1999) dT-PCG & Voller-Prakash (1987) Enthalpy PCG (Slice 20)
# ============================================================================


# =============================================================================
# Slice 21: Thermal Expansion (Symmetric Pass A/B), Shared Surface Unity Gradient
#           & Conservative CSS Marangoni Thermocapillary Stress
# =============================================================================

type
  ThermExpCtx[T: SomeFloat] = object
    n: int
    invMSingle, mSingle, rho0Ref, invRho0Ref, wSelf, omega, alphaTilde, relaxEps: T
    h2, invH, cW, cGradW: T
    isMultiphase, useSlab, ffHasOv, hasStatic, sbHasOv: bool
    ffMax, sbMax: int32
    kernel: FluidKernel[T]
    posPred: ptr UncheckedArray[Vec3[T]]
    dpVec: ptr UncheckedArray[Vec3[T]]
    px, py, pz: ptr UncheckedArray[T]
    dpx, dpy, dpz: ptr UncheckedArray[T]
    lam, dLam, rho, thermVol0: ptr UncheckedArray[T]
    pMass, pInvMass: ptr UncheckedArray[T]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbx, sby, sbz, sbPsi: ptr UncheckedArray[T]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    sbOff, sbIdx: ptr UncheckedArray[int32]

proc populateThermVol0*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  ## Precomputes per-particle thermally expanded rest volume V_{0,i}(T_i) = m_i / rho_{0,i}(T_i).
  let nf = f.pos.len
  if nf == 0: return
  if f.scratch.thermVol0.len < nf:
    f.ensureSurfaceScratch(nf)
  if f.temp.len != nf:
    let tDef =
      if f.isMultiphase and f.phases.len > 0: f.phases[0].buoyancy.tRef
      else: f.cfg.buoyancy.tRef
    f.initThermalState(tDef)
  if f.isMultiphase:
    for i in 0 ..< nf:
      let p = int(f.phaseId[i])
      let rho0T = evalThermalRestDensity(f.phases[p].buoyancy, f.phases[p].restDensity, f.temp[i])
      f.scratch.thermVol0[i] = f.pMass[i] / rho0T
  else:
    let m = f.particleMass
    let rho0Ref = f.cfg.restDensity
    let bDef = f.cfg.buoyancy
    for i in 0 ..< nf:
      let rho0T = evalThermalRestDensity(bDef, rho0Ref, f.temp[i])
      f.scratch.thermVol0[i] = m / rho0T

proc thermExpPassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ThermExpCtx[T]](rawCtx)
  let h2 = c.h2
  for i in startIdx ..< endIdx:
    let pxi = if c.useSlab: c.px[i] else: c.posPred[i].x
    let pyi = if c.useSlab: c.py[i] else: c.posPred[i].y
    let pzi = if c.useSlab: c.pz[i] else: c.posPred[i].z
    let v0i = c.thermVol0[i]
    let wi = if c.isMultiphase: c.pInvMass[i] else: c.invMSingle
    var phi = v0i * c.wSelf
    var gxI = T(0); var gyI = T(0); var gzI = T(0)
    var sumG = T(0)

    template accF(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let rx = pxi - (if c.useSlab: c.px[j] else: c.posPred[j].x)
        let ry = pyi - (if c.useSlab: c.py[j] else: c.posPred[j].y)
        let rz = pzi - (if c.useSlab: c.pz[j] else: c.posPred[j].z)
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < h2:
          let r = sqrt(r2)
          let v0j = c.thermVol0[j]
          let wj = if c.isMultiphase: c.pInvMass[j] else: c.invMSingle
          if c.useSlab:
            let q = r * c.invH
            let d = T(1) - q
            let d2 = d * d
            phi += v0j * c.cW * (d2 * d2) * (T(1) + T(4) * q)
            let gs = c.cGradW * (d2 * d) * v0j
            let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
            gxI += gx; gyI += gy; gzI += gz
            sumG += wj * (gx * gx + gy * gy + gz * gz)
          else:
            phi += v0j * evalW(c.kernel, r)
            let g = evalGradW(c.kernel, vec3(rx, ry, rz), r) * v0j
            gxI += g.x; gyI += g.y; gzI += g.z
            sumG += wj * lengthSq(g)

    if c.useSlab:
      let cnt = int(c.ffCnt[i])
      let base = i * int(c.ffMax)
      let lim = min(cnt, int(c.ffMax))
      for k in 0 ..< lim: accF(c.ffSlab[base + k])
      if c.ffHasOv and cnt > int(c.ffMax):
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accF(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accF(c.ffIdx[e])

    if c.hasStatic:
      template accB(bIdx: int32) =
        let b = int(bIdx)
        let rx = pxi - (if c.useSlab: c.sbx[b] else: c.sbPos[b].x)
        let ry = pyi - (if c.useSlab: c.sby[b] else: c.sbPos[b].y)
        let rz = pzi - (if c.useSlab: c.sbz[b] else: c.sbPos[b].z)
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < h2:
          let r = sqrt(r2)
          # Strictly geometric wall volume V_b = psi_b / rho0_ref (Note 082 Trap 3)
          let vb = c.sbPsi[b] * c.invRho0Ref
          if c.useSlab:
            let q = r * c.invH
            let d = T(1) - q
            let d2 = d * d
            phi += vb * c.cW * (d2 * d2) * (T(1) + T(4) * q)
            let gs = c.cGradW * (d2 * d) * vb
            gxI += rx * gs; gyI += ry * gs; gzI += rz * gs
          else:
            phi += vb * evalW(c.kernel, r)
            let g = evalGradW(c.kernel, vec3(rx, ry, rz), r) * vb
            gxI += g.x; gyI += g.y; gzI += g.z

      if c.useSlab:
        let scnt = int(c.sbCnt[i])
        let sbase = i * int(c.sbMax)
        let slim = min(scnt, int(c.sbMax))
        for k in 0 ..< slim: accB(c.sbSlab[sbase + k])
        if c.sbHasOv and scnt > int(c.sbMax):
          for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): accB(c.sbOvIdx[e])
      else:
        for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]): accB(c.sbIdx[e])

    sumG += wi * (gxI * gxI + gyI * gyI + gzI * gzI)
    let mi = if c.isMultiphase: c.pMass[i] else: c.mSingle
    c.rho[i] = phi * (mi / max(v0i, T(1e-30)))
    let ci = phi - T(1)
    if ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
    else:
      var dl = -(ci + c.alphaTilde * c.lam[i]) / (sumG + c.alphaTilde + c.relaxEps)
      let nl = min(T(0), c.lam[i] + dl)
      dl = nl - c.lam[i]
      c.lam[i] = nl
      c.dLam[i] = dl

proc thermExpPassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  ## Symmetric volume-fraction Pass B: dp_i = omega * w_i * sum_j (dLam_i * V_{0,j} + dLam_j * V_{0,i}) * gradW_ij.
  ## Exact pairwise linear and angular momentum conservation for non-uniform T_i != T_j (Note 083 Trap 2).
  let c = cast[ptr ThermExpCtx[T]](rawCtx)
  let h2 = c.h2
  for i in startIdx ..< endIdx:
    let pxi = if c.useSlab: c.px[i] else: c.posPred[i].x
    let pyi = if c.useSlab: c.py[i] else: c.posPred[i].y
    let pzi = if c.useSlab: c.pz[i] else: c.posPred[i].z
    let dli = c.dLam[i]
    let v0i = c.thermVol0[i]
    var dx = T(0); var dy = T(0); var dz = T(0)

    template accFB(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let symW = dli * c.thermVol0[j] + c.dLam[j] * v0i
        if symW != T(0):
          let rx = pxi - (if c.useSlab: c.px[j] else: c.posPred[j].x)
          let ry = pyi - (if c.useSlab: c.py[j] else: c.posPred[j].y)
          let rz = pzi - (if c.useSlab: c.pz[j] else: c.posPred[j].z)
          let r2 = rx * rx + ry * ry + rz * rz
          if r2 < h2:
            if c.useSlab:
              let d = T(1) - sqrt(r2) * c.invH
              let gs = c.cGradW * (d * d * d) * symW
              dx += rx * gs; dy += ry * gs; dz += rz * gs
            else:
              let g = evalGradW(c.kernel, vec3(rx, ry, rz), sqrt(r2)) * symW
              dx += g.x; dy += g.y; dz += g.z

    if c.useSlab:
      let cnt = int(c.ffCnt[i])
      let base = i * int(c.ffMax)
      let lim = min(cnt, int(c.ffMax))
      for k in 0 ..< lim: accFB(c.ffSlab[base + k])
      if c.ffHasOv and cnt > int(c.ffMax):
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accFB(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accFB(c.ffIdx[e])

    if dli != T(0) and c.hasStatic:
      template accSB(bIdx: int32) =
        let b = int(bIdx)
        let rx = pxi - (if c.useSlab: c.sbx[b] else: c.sbPos[b].x)
        let ry = pyi - (if c.useSlab: c.sby[b] else: c.sbPos[b].y)
        let rz = pzi - (if c.useSlab: c.sbz[b] else: c.sbPos[b].z)
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < h2:
          let vb = c.sbPsi[b] * c.invRho0Ref
          if c.useSlab:
            let d = T(1) - sqrt(r2) * c.invH
            let gs = c.cGradW * (d * d * d) * (vb * dli)
            dx += rx * gs; dy += ry * gs; dz += rz * gs
          else:
            let g = evalGradW(c.kernel, vec3(rx, ry, rz), sqrt(r2)) * (vb * dli)
            dx += g.x; dy += g.y; dz += g.z

      if c.useSlab:
        let scnt = int(c.sbCnt[i])
        let sbase = i * int(c.sbMax)
        let slim = min(scnt, int(c.sbMax))
        for k in 0 ..< slim: accSB(c.sbSlab[sbase + k])
        if c.sbHasOv and scnt > int(c.sbMax):
          for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): accSB(c.sbOvIdx[e])
      else:
        for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]): accSB(c.sbIdx[e])

    let wi = if c.isMultiphase: c.pInvMass[i] else: c.invMSingle
    let scale = c.omega * wi
    if c.useSlab:
      c.dpx[i] = dx * scale
      c.dpy[i] = dy * scale
      c.dpz[i] = dz * scale
    else:
      c.dpVec[i] = vec3(dx * scale, dy * scale, dz * scale)

type
  SurfGrad1Ctx[T: SomeFloat] = object
    n: int
    vol0Single, invRho0Ref, h, h2, invH, cGradW: T
    isMultiphase, useSlab, ffHasOv, hasStatic, sbHasOv, hasDyn, dbHasOv, computeWallGrad, computeWallVel: bool
    ffMax, sbMax, dbMax: int32
    kernel: FluidKernel[T]
    singleSurfBc: ThermalSurfaceBcDef[T]
    posVec: ptr UncheckedArray[Vec3[T]]
    px, py, pz: ptr UncheckedArray[T]
    pMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbx, sby, sbz, sbPsi: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbx, dby, dbz, dbPsi: ptr UncheckedArray[T]
    dbVel: ptr UncheckedArray[Vec3[T]]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    sbOff, sbIdx: ptr UncheckedArray[int32]
    dbCnt, dbSlab, dbOvOff, dbOvIdx: ptr UncheckedArray[int32]
    dbOff, dbIdx: ptr UncheckedArray[int32]
    g1x, g1y, g1z, delta: ptr UncheckedArray[T]
    wgx, wgy, wgz, wSum: ptr UncheckedArray[T]
    wvx, wvy, wvz: ptr UncheckedArray[T]

proc surfGrad1Worker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SurfGrad1Ctx[T]](rawCtx)
  let h = c.h; let h2 = c.h2
  for i in startIdx ..< endIdx:
    let xi = if c.useSlab: c.px[i] else: c.posVec[i].x
    let yi = if c.useSlab: c.py[i] else: c.posVec[i].y
    let zi = if c.useSlab: c.pz[i] else: c.posVec[i].z
    var gx = T(0); var gy = T(0); var gz = T(0)
    var wgx = T(0); var wgy = T(0); var wgz = T(0); var wsum = T(0)
    var wvx = T(0); var wvy = T(0); var wvz = T(0)

    template accF(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let rx = xi - (if c.useSlab: c.px[j] else: c.posVec[j].x)
        let ry = yi - (if c.useSlab: c.py[j] else: c.posVec[j].y)
        let rz = zi - (if c.useSlab: c.pz[j] else: c.posVec[j].z)
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < h2 and r2 > T(1e-24):
          let v0j =
            if c.isMultiphase: c.pMass[j] / c.phases[int(c.phaseId[j])].restDensity
            else: c.vol0Single
          if c.useSlab:
            let d = T(1) - sqrt(r2) * c.invH
            let gs = c.cGradW * (d * d * d) * v0j
            gx += rx * gs; gy += ry * gs; gz += rz * gs
          else:
            let g = evalGradW(c.kernel, vec3(rx, ry, rz), sqrt(r2)) * v0j
            gx += g.x; gy += g.y; gz += g.z

    if c.useSlab:
      let cnt = int(c.ffCnt[i])
      let base = i * int(c.ffMax)
      let lim = min(cnt, int(c.ffMax))
      for k in 0 ..< lim: accF(c.ffSlab[base + k])
      if c.ffHasOv and cnt > int(c.ffMax):
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accF(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accF(c.ffIdx[e])

    if c.hasStatic:
      template accS(bIdx: int32) =
        let b = int(bIdx)
        let rx = xi - (if c.useSlab: c.sbx[b] else: c.sbPos[b].x)
        let ry = yi - (if c.useSlab: c.sby[b] else: c.sbPos[b].y)
        let rz = zi - (if c.useSlab: c.sbz[b] else: c.sbPos[b].z)
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < h2 and r2 > T(1e-24):
          let vb = c.sbPsi[b] * c.invRho0Ref
          let r = sqrt(r2)
          if c.useSlab:
            let d = T(1) - r * c.invH
            let gs = c.cGradW * (d * d * d) * vb
            gx += rx * gs; gy += ry * gs; gz += rz * gs
            if c.computeWallGrad:
              wgx -= rx * gs; wgy -= ry * gs; wgz -= rz * gs
              wsum += vb * evalW(c.kernel, r)
          else:
            let g = evalGradW(c.kernel, vec3(rx, ry, rz), r) * vb
            gx += g.x; gy += g.y; gz += g.z
            if c.computeWallGrad:
              wgx -= g.x; wgy -= g.y; wgz -= g.z
              wsum += vb * evalW(c.kernel, r)

      if c.useSlab:
        let scnt = int(c.sbCnt[i])
        let sbase = i * int(c.sbMax)
        let slim = min(scnt, int(c.sbMax))
        for k in 0 ..< slim: accS(c.sbSlab[sbase + k])
        if c.sbHasOv and scnt > int(c.sbMax):
          for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): accS(c.sbOvIdx[e])
      else:
        for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]): accS(c.sbIdx[e])

    if c.hasDyn:
      template accD(bIdx: int32) =
        let b = int(bIdx)
        let rx = xi - (if c.useSlab: c.dbx[b] else: c.dbPos[b].x)
        let ry = yi - (if c.useSlab: c.dby[b] else: c.dbPos[b].y)
        let rz = zi - (if c.useSlab: c.dbz[b] else: c.dbPos[b].z)
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < h2 and r2 > T(1e-24):
          let vb = c.dbPsi[b] * c.invRho0Ref
          let r = sqrt(r2)
          if c.useSlab:
            let d = T(1) - r * c.invH
            let gs = c.cGradW * (d * d * d) * vb
            gx += rx * gs; gy += ry * gs; gz += rz * gs
            if c.computeWallGrad:
              wgx -= rx * gs; wgy -= ry * gs; wgz -= rz * gs
              wsum += vb * evalW(c.kernel, r)
          else:
            let g = evalGradW(c.kernel, vec3(rx, ry, rz), r) * vb
            gx += g.x; gy += g.y; gz += g.z
            if c.computeWallGrad:
              wgx -= g.x; wgy -= g.y; wgz -= g.z
              wsum += vb * evalW(c.kernel, r)
          if c.computeWallVel and c.dbVel != nil:
            let wvW = vb * evalW(c.kernel, r)
            wvx += wvW * c.dbVel[b].x; wvy += wvW * c.dbVel[b].y; wvz += wvW * c.dbVel[b].z

      if c.useSlab:
        let dcnt = int(c.dbCnt[i])
        let dbase = i * int(c.dbMax)
        let dlim = min(dcnt, int(c.dbMax))
        for k in 0 ..< dlim: accD(c.dbSlab[dbase + k])
        if c.dbHasOv and dcnt > int(c.dbMax):
          for e in int(c.dbOvOff[i]) ..< int(c.dbOvOff[i + 1]): accD(c.dbOvIdx[e])
      else:
        for e in int(c.dbOff[i]) ..< int(c.dbOff[i + 1]): accD(c.dbIdx[e])

    c.g1x[i] = gx
    c.g1y[i] = gy
    c.g1z[i] = gz
    let gLen = sqrt(gx * gx + gy * gy + gz * gz)
    let sbc = if c.isMultiphase: c.phases[int(c.phaseId[i])].thermalSurfaceBc else: c.singleSurfBc
    let gMin = if sbc.surfaceGradMin > T(0): sbc.surfaceGradMin else: T(0.05)
    let xi1 = if sbc.deltaXi > T(0): sbc.deltaXi else: T(1.0)
    c.delta[i] = if gLen * h >= gMin: (T(2) * gLen) / xi1 else: T(0)
    if c.computeWallGrad:
      c.wgx[i] = wgx; c.wgy[i] = wgy; c.wgz[i] = wgz; c.wSum[i] = wsum
    if c.computeWallVel:
      if wsum > T(0):
        let invWs = T(1) / wsum
        c.wvx[i] = wvx * invWs; c.wvy[i] = wvy * invWs; c.wvz[i] = wvz * invWs
      else:
        c.wvx[i] = T(0); c.wvy[i] = T(0); c.wvz[i] = T(0)

proc computeSurfaceUnityGrad*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  useSlab: bool;
  pool: ptr ForkJoinPool;
  hasDyn: bool = false;
  dbPos: ptr UncheckedArray[Vec3[T]] = nil;
  dbx: ptr UncheckedArray[T] = nil;
  dby: ptr UncheckedArray[T] = nil;
  dbz: ptr UncheckedArray[T] = nil;
  dbPsi: ptr UncheckedArray[T] = nil;
  dbMax: int32 = 0'i32;
  dbHasOv: bool = false;
  dbCnt: ptr UncheckedArray[int32] = nil;
  dbSlab: ptr UncheckedArray[int32] = nil;
  dbOvOff: ptr UncheckedArray[int32] = nil;
  dbOvIdx: ptr UncheckedArray[int32] = nil;
  dbOff: ptr UncheckedArray[int32] = nil;
  dbIdx: ptr UncheckedArray[int32] = nil;
  computeWallGrad: bool = false;
  dbVel: ptr UncheckedArray[Vec3[T]] = nil;
  computeWallVel: bool = false;
) =
  ## Computes boundary-masked surface unity gradient grad1_i and unified surface delta_i = 2*|grad1_i|/Xi1
  ## shared across Conservative CSS Marangoni and Bierwisch (2021) thermal surface BCs.
  let nf = f.pos.len
  if nf == 0: return
  if f.scratch.surfGrad1X.len < nf:
    f.ensureSurfaceScratch(nf)
  let doWallVel = computeWallVel and computeWallGrad
  if doWallVel and f.scratch.wallVelX.len < nf:
    f.scratch.wallVelX.setLen(max(16, nf))
    f.scratch.wallVelY.setLen(max(16, nf))
    f.scratch.wallVelZ.setLen(max(16, nf))
  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  let hasStatic = f.staticBoundaryPos.len > 0
  var ctx = SurfGrad1Ctx[T](
    n: nf,
    vol0Single: vol0,
    invRho0Ref: T(1) / f.cfg.restDensity,
    h: f.kernel.h, h2: f.kernel.h2, invH: f.kernel.invH, cGradW: f.kernel.cGradW,
    isMultiphase: f.isMultiphase,
    useSlab: useSlab,
    ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
    hasStatic: hasStatic,
    sbHasOv: useSlab and hasStatic and f.scratch.sbSlab.hasOverflow,
    hasDyn: hasDyn,
    dbHasOv: useSlab and hasDyn and dbHasOv,
    computeWallGrad: computeWallGrad,
    computeWallVel: doWallVel,
    ffMax: f.scratch.ffSlab.maxSlab,
    sbMax: f.scratch.sbSlab.maxSlab,
    dbMax: dbMax,
    kernel: f.kernel,
    singleSurfBc: f.cfg.thermalSurfaceBc,
    posVec: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    px: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]) else: nil,
    py: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]) else: nil,
    pz: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]) else: nil,
    pMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if f.isMultiphase and f.phases.len > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    sbPos: if hasStatic: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
    sbx: if useSlab and hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
    sby: if useSlab and hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
    sbz: if useSlab and hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
    sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
    dbPos: dbPos, dbx: dbx, dby: dby, dbz: dbz, dbPsi: dbPsi,
    dbVel: if doWallVel and hasDyn: dbVel else: nil,
    ffCnt: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]) else: nil,
    ffSlab: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]) else: nil,
    ffOvOff: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]) else: nil,
    ffOvIdx: if useSlab and f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    ffOff: if not useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
    ffIdx: if not useSlab and f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
    sbCnt: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
    sbSlab: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
    sbOvOff: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
    sbOvIdx: if useSlab and hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
    sbOff: if (not useSlab) and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]) else: nil,
    sbIdx: if (not useSlab) and hasStatic and f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
    dbCnt: dbCnt, dbSlab: dbSlab, dbOvOff: dbOvOff, dbOvIdx: dbOvIdx,
    dbOff: dbOff, dbIdx: dbIdx,
    g1x: cast[ptr UncheckedArray[T]](addr f.scratch.surfGrad1X[0]),
    g1y: cast[ptr UncheckedArray[T]](addr f.scratch.surfGrad1Y[0]),
    g1z: cast[ptr UncheckedArray[T]](addr f.scratch.surfGrad1Z[0]),
    delta: cast[ptr UncheckedArray[T]](addr f.scratch.surfDelta[0]),
    wgx: if computeWallGrad: cast[ptr UncheckedArray[T]](addr f.scratch.wallGradX[0]) else: nil,
    wgy: if computeWallGrad: cast[ptr UncheckedArray[T]](addr f.scratch.wallGradY[0]) else: nil,
    wgz: if computeWallGrad: cast[ptr UncheckedArray[T]](addr f.scratch.wallGradZ[0]) else: nil,
    wSum: if computeWallGrad: cast[ptr UncheckedArray[T]](addr f.scratch.wallWSum[0]) else: nil,
    wvx: if doWallVel: cast[ptr UncheckedArray[T]](addr f.scratch.wallVelX[0]) else: nil,
    wvy: if doWallVel: cast[ptr UncheckedArray[T]](addr f.scratch.wallVelY[0]) else: nil,
    wvz: if doWallVel: cast[ptr UncheckedArray[T]](addr f.scratch.wallVelZ[0]) else: nil,
  )
  if pool != nil:
    pool[].parallelFor(nf, 32, surfGrad1Worker[T], addr ctx)
  else:
    surfGrad1Worker[T](0, nf, addr ctx)

type
  MarangoniCtx[T: SomeFloat] = object
    n, numPhases: int
    mSingle, invMSingle, rho0Single, dt, h, h2, invH, cGradW: T
    isMultiphase, hasInterfacial, useSlab, ffHasOv, hasStatic, sbHasOv: bool
    ffMax, sbMax: int32
    kernel: FluidKernel[T]
    singleMar: MarangoniDef[T]
    posVec: ptr UncheckedArray[Vec3[T]]
    px, py, pz: ptr UncheckedArray[T]
    rho, temp, pMass, pInvMass, cssVol: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    intMat: ptr UncheckedArray[InterfacialTensionPairDef[T]]
    g1x, g1y, g1z: ptr UncheckedArray[T]
    marPi: ptr UncheckedArray[SymMat3[T]]
    dvx, dvy, dvz: ptr UncheckedArray[T]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbx, sby, sbz, sbPsi: ptr UncheckedArray[T]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    sbOff, sbIdx: ptr UncheckedArray[int32]

proc marangoniBuildTensorWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr MarangoniCtx[T]](rawCtx)
  let h2 = c.h2
  for i in startIdx ..< endIdx:
    let mDef = if c.isMultiphase: c.phases[int(c.phaseId[i])].marangoni else: c.singleMar
    var pi = evalMarangoniStressTensor(mDef, vec3(c.g1x[i], c.g1y[i], c.g1z[i]), c.temp[i], c.h)
    if c.hasInterfacial:
      let phaseI = int(c.phaseId[i])
      let nP = c.numPhases
      let xi = if c.useSlab: c.px[i] else: c.posVec[i].x
      let yi = if c.useSlab: c.py[i] else: c.posVec[i].y
      let zi = if c.useSlab: c.pz[i] else: c.posVec[i].z
      let xi1 = if mDef.deltaXi > T(0): mDef.deltaXi else: T(1.0)
      let gMin = if mDef.surfaceGradMin > T(0): mDef.surfaceGradMin else: T(0.05)
      for beta in 0 ..< nP:
        if beta == phaseI: continue
        let pair = c.intMat[phaseI * nP + beta]
        if pair.sigma0 == T(0) and pair.sigmaT == T(0): continue
        var gx = T(0); var gy = T(0); var gz = T(0)
        template accG(jIdx: int32) =
          let j = int(jIdx)
          if j != i and int(c.phaseId[j]) == beta:
            let rx = xi - (if c.useSlab: c.px[j] else: c.posVec[j].x)
            let ry = yi - (if c.useSlab: c.py[j] else: c.posVec[j].y)
            let rz = zi - (if c.useSlab: c.pz[j] else: c.posVec[j].z)
            let r2 = rx * rx + ry * ry + rz * rz
            if r2 < h2 and r2 > T(1e-24):
              let vj = c.cssVol[j]
              if c.useSlab:
                let d = T(1) - sqrt(r2) * c.invH
                let gs = c.cGradW * (d * d * d) * vj
                gx += rx * gs; gy += ry * gs; gz += rz * gs
              else:
                let gw = evalGradW(c.kernel, vec3(rx, ry, rz), sqrt(r2))
                gx += gw.x * vj; gy += gw.y * vj; gz += gw.z * vj
        if c.useSlab:
          let cnt = int(c.ffCnt[i])
          let base = i * int(c.ffMax)
          let lim = min(cnt, int(c.ffMax))
          for k in 0 ..< lim: accG(c.ffSlab[base + k])
          if c.ffHasOv and cnt > int(c.ffMax):
            for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accG(c.ffOvIdx[e])
        else:
          for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accG(c.ffIdx[e])
        accumInterfacialCssTensor(pi, pair, vec3(gx, gy, gz), c.temp[i], c.h, xi1, gMin)
    c.marPi[i] = pi

proc marangoniFluidForceWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  ## Hu-Adams volume-weighted CSS divergence: F_i = sum_j (V_i^2 Pi_i + V_j^2 Pi_j) gradW_ij.
  ## Density-ratio-invariant for multiphase and algebraically identical for single-phase.
  let c = cast[ptr MarangoniCtx[T]](rawCtx)
  let h2 = c.h2
  for i in startIdx ..< endIdx:
    let xi = if c.useSlab: c.px[i] else: c.posVec[i].x
    let yi = if c.useSlab: c.py[i] else: c.posVec[i].y
    let zi = if c.useSlab: c.pz[i] else: c.posVec[i].z
    let vi = c.cssVol[i]
    let vi2 = vi * vi
    let piI = c.marPi[i]
    var fx = T(0); var fy = T(0); var fz = T(0)

    template accF(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let rx = xi - (if c.useSlab: c.px[j] else: c.posVec[j].x)
        let ry = yi - (if c.useSlab: c.py[j] else: c.posVec[j].y)
        let rz = zi - (if c.useSlab: c.pz[j] else: c.posVec[j].z)
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < h2 and r2 > T(1e-24):
          var gwx, gwy, gwz: T
          if c.useSlab:
            let d = T(1) - sqrt(r2) * c.invH
            let gs = c.cGradW * (d * d * d)
            gwx = rx * gs; gwy = ry * gs; gwz = rz * gs
          else:
            let gw = evalGradW(c.kernel, vec3(rx, ry, rz), sqrt(r2))
            gwx = gw.x; gwy = gw.y; gwz = gw.z
          let vj = c.cssVol[j]
          let vj2 = vj * vj
          let pI = mulSymMat3Vec3(piI, gwx, gwy, gwz)
          let pJ = mulSymMat3Vec3(c.marPi[j], gwx, gwy, gwz)
          fx += pI.x * vi2 + pJ.x * vj2
          fy += pI.y * vi2 + pJ.y * vj2
          fz += pI.z * vi2 + pJ.z * vj2

    if c.useSlab:
      let cnt = int(c.ffCnt[i])
      let base = i * int(c.ffMax)
      let lim = min(cnt, int(c.ffMax))
      for k in 0 ..< lim: accF(c.ffSlab[base + k])
      if c.ffHasOv and cnt > int(c.ffMax):
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accF(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accF(c.ffIdx[e])

    let invMi = if c.isMultiphase: c.pInvMass[i] else: c.invMSingle
    let scale = c.dt * invMi
    c.dvx[i] = fx * scale
    c.dvy[i] = fy * scale
    c.dvz[i] = fz * scale

proc applyMarangoniCss*[T: SomeFloat](
  f: var PbfFluidSystem[T]; subDt: T; useSlab: bool; pool: ptr ForkJoinPool
) =
  ## Applies pairwise-antisymmetric Hu-Adams volume-weighted Conservative CSS stress
  ## (coexisting free-surface Marangoni + multi-phase liquid-liquid interfacial tension)
  ## using precomputed f.scratch.surfGrad1X/Y/Z and current f.temp.
  let nf = f.pos.len
  let hasMar = f.hasActiveMarangoni()
  let hasInt = f.hasActiveInterfacialTension()
  if nf == 0 or subDt <= T(0) or not (hasMar or hasInt):
    return
  if f.temp.len != nf:
    let tDef = if f.isMultiphase and f.phases.len > 0: f.phases[0].marangoni.tRef else: f.cfg.marangoni.tRef
    f.initThermalState(tDef)
  if f.scratch.marPi.len < nf or f.scratch.cssVol.len < nf:
    f.ensureSurfaceScratch(nf)
  for i in 0 ..< nf:
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let rho0i = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
    let rhoi = if f.scratch.rho[i] > T(0): max(f.scratch.rho[i], T(0.25) * rho0i) else: rho0i
    f.scratch.cssVol[i] = mi / rhoi
  let hasStatic = f.staticBoundaryPos.len > 0
  var ctx = MarangoniCtx[T](
    n: nf,
    numPhases: f.phases.len,
    mSingle: f.particleMass,
    invMSingle: f.invParticleMass,
    rho0Single: f.cfg.restDensity,
    dt: subDt,
    h: f.kernel.h, h2: f.kernel.h2, invH: f.kernel.invH, cGradW: f.kernel.cGradW,
    isMultiphase: f.isMultiphase,
    hasInterfacial: hasInt,
    useSlab: useSlab,
    ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
    hasStatic: hasStatic,
    sbHasOv: useSlab and hasStatic and f.scratch.sbSlab.hasOverflow,
    ffMax: f.scratch.ffSlab.maxSlab,
    sbMax: f.scratch.sbSlab.maxSlab,
    kernel: f.kernel,
    singleMar: f.cfg.marangoni,
    posVec: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    px: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]) else: nil,
    py: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]) else: nil,
    pz: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]) else: nil,
    rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    temp: cast[ptr UncheckedArray[T]](addr f.temp[0]),
    pMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    pInvMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pInvMass[0]) else: nil,
    cssVol: cast[ptr UncheckedArray[T]](addr f.scratch.cssVol[0]),
    phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if f.isMultiphase and f.phases.len > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    intMat: if hasInt: cast[ptr UncheckedArray[InterfacialTensionPairDef[T]]](addr f.interfacialTensionMatrix[0]) else: nil,
    g1x: cast[ptr UncheckedArray[T]](addr f.scratch.surfGrad1X[0]),
    g1y: cast[ptr UncheckedArray[T]](addr f.scratch.surfGrad1Y[0]),
    g1z: cast[ptr UncheckedArray[T]](addr f.scratch.surfGrad1Z[0]),
    marPi: cast[ptr UncheckedArray[SymMat3[T]]](addr f.scratch.marPi[0]),
    dvx: cast[ptr UncheckedArray[T]](addr f.scratch.marDvX[0]),
    dvy: cast[ptr UncheckedArray[T]](addr f.scratch.marDvY[0]),
    dvz: cast[ptr UncheckedArray[T]](addr f.scratch.marDvZ[0]),
    sbPos: if hasStatic: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
    sbx: if useSlab and hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
    sby: if useSlab and hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
    sbz: if useSlab and hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
    sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
    ffCnt: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]) else: nil,
    ffSlab: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]) else: nil,
    ffOvOff: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]) else: nil,
    ffOvIdx: if useSlab and f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    ffOff: if not useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
    ffIdx: if not useSlab and f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
    sbCnt: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
    sbSlab: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
    sbOvOff: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
    sbOvIdx: if useSlab and hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
    sbOff: if (not useSlab) and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]) else: nil,
    sbIdx: if (not useSlab) and hasStatic and f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
  )
  if pool != nil:
    pool[].parallelFor(nf, 32, marangoniBuildTensorWorker[T], addr ctx)
    pool[].parallelFor(nf, 32, marangoniFluidForceWorker[T], addr ctx)
  else:
    marangoniBuildTensorWorker[T](0, nf, addr ctx)
    marangoniFluidForceWorker[T](0, nf, addr ctx)

  if useSlab:
    for i in 0 ..< nf:
      f.vel[i].x += f.scratch.marDvX[i]
      f.vel[i].y += f.scratch.marDvY[i]
      f.vel[i].z += f.scratch.marDvZ[i]
      f.scratch.velX[i] = f.vel[i].x
      f.scratch.velY[i] = f.vel[i].y
      f.scratch.velZ[i] = f.vel[i].z
  else:
    for i in 0 ..< nf:
      f.vel[i].x += f.scratch.marDvX[i]
      f.vel[i].y += f.scratch.marDvY[i]
      f.vel[i].z += f.scratch.marDvZ[i]


type
  TlWettingCtx[T: SomeFloat] = object
    n, numPhases: int
    vol0Single, invMSingle, dt, h, h2, invH, cGradW: T
    isMultiphase, hasInterfacial, useSlab, ffHasOv, hasTemp: bool
    ffMax: int32
    kernel: FluidKernel[T]
    singleWet: WettingModel[T]
    posVec, velVec: ptr UncheckedArray[Vec3[T]]
    px, py, pz: ptr UncheckedArray[T]
    vx, vy, vz: ptr UncheckedArray[T]
    pMass, pInvMass, temp: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    intMat: ptr UncheckedArray[InterfacialTensionPairDef[T]]
    intAng: ptr UncheckedArray[T]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    g1x, g1y, g1z, wgx, wgy, wgz, wSum: ptr UncheckedArray[T]
    tlx, tly, tlz: ptr UncheckedArray[T]
    # Slice 24 dynamic wetting
    dtWet: T
    muSingle: T
    useWallVel, useSlabVel: bool
    wvx, wvy, wvz: ptr UncheckedArray[T]

proc tlWettingWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr TlWettingCtx[T]](rawCtx)
  let h = c.h; let h2 = c.h2
  for i in startIdx ..< endIdx:
    c.tlx[i] = T(0); c.tly[i] = T(0); c.tlz[i] = T(0)
    let wsum = c.wSum[i]
    if wsum <= T(0): continue
    let gw = vec3(c.wgx[i], c.wgy[i], c.wgz[i])
    if lengthSq(gw) <= T(1e-24): continue

    let alpha = if c.isMultiphase: int(c.phaseId[i]) else: 0
    let volI =
      if c.isMultiphase: c.pMass[i] / c.phases[alpha].restDensity
      else: c.vol0Single
    let invMi = if c.isMultiphase: c.pInvMass[i] else: c.invMSingle
    var fTl = zeroVec3[T]()

    # 1. Free-surface wetting (single-phase or per-phase)
    let wModel =
      if c.isMultiphase:
        if c.phases[alpha].wetting.enabled and c.phases[alpha].wetting.sigma0 > T(0):
          c.phases[alpha].wetting
        else:
          c.singleWet
      else:
        c.singleWet
    if wModel.enabled and wModel.sigma0 > T(0):
      let gx = c.g1x[i]; let gy = c.g1y[i]; let gz = c.g1z[i]
      let gLen = sqrt(gx * gx + gy * gy + gz * gz)
      let gEps = if wModel.gradEps > T(0): wModel.gradEps else: T(1e-6)
      if gLen * h >= T(0.05) and gLen > gEps:
        let invG = T(1) / gLen
        let nOut = vec3(-gx * invG, -gy * invG, -gz * invG)
        let xi1 = if wModel.xi1 > T(0): wModel.xi1 else: T(1.0017)
        let deltaSurf = (T(2) * gLen) / xi1
        if not hasDynamicWetting(wModel):
          fTl = fTl + evalTripleLineYoungForce(
            volI, wModel.sigma0, cos(wModel.contactAngleRad), deltaSurf, wModel.xiWallTl, nOut, gw
          )
        else:
          # Slice 24: thermocapillary sigma(T)/theta(T) + velocity-regularized hysteresis + secant-damped Cox-Voinov
          let ti = if c.hasTemp: c.temp[i] else: T(0)
          let (sigI, thEq, thRec, thAdv) = evalWettingSigmaAndAngles(wModel, ti, c.hasTemp)
          let gwLen = length(gw)
          let nw = gw * (T(1) / gwLen)
          let tRaw = nOut - nw * dot(nOut, nw)
          let tLen = length(tRaw)
          var cEff = cos(thEq)
          if tLen > T(1e-12) and hasVelocityDependentWetting(wModel):
            let tHat = tRaw * (T(1) / tLen)
            let vi = c.velVec[i]
            var vw = zeroVec3[T]()
            if c.useWallVel:
              vw = vec3(c.wvx[i], c.wvy[i], c.wvz[i])
            let uCl = dot(vi - vw, tHat)
            let xiW = if wModel.xiWallTl > T(0): wModel.xiWallTl else: T(XiWallTripleLineWendlandC2)
            let deltaW = (T(2) * gwLen) / xiW
            let aStiff = c.dtWet * invMi * volI * sigI * deltaSurf * deltaW * tLen
            var muF = wModel.coxVoinovViscosity
            if muF <= T(0):
              let rh = if c.isMultiphase: c.phases[alpha].rheology else: defaultRheology[T]()
              muF = if c.isMultiphase: rh.viscosity else: c.muSingle
              if muF < T(0): muF = T(0)
            cEff = evalDynamicWettingCosTheta(wModel, sigI, thEq, thRec, thAdv, uCl, muF, aStiff)
          fTl = fTl + evalTripleLineYoungForce(
            volI, sigI, cEff, deltaSurf, wModel.xiWallTl, nOut, gw
          )

    # 2. Multi-phase liquid-liquid-solid wetting via supplementary contact angle matrix
    if c.hasInterfacial and c.isMultiphase and c.numPhases >= 2:
      let xi = if c.useSlab: c.px[i] else: c.posVec[i].x
      let yi = if c.useSlab: c.py[i] else: c.posVec[i].y
      let zi = if c.useSlab: c.pz[i] else: c.posVec[i].z
      let ti = if c.hasTemp: c.temp[i] else: T(0)
      let xi1 = if wModel.xi1 > T(0): wModel.xi1 else: T(1.0017)
      let xiW = if wModel.xiWallTl > T(0): wModel.xiWallTl else: T(XiWallTripleLineWendlandC2)
      for beta in 0 ..< c.numPhases:
        if beta == alpha: continue
        let idx = alpha * c.numPhases + beta
        let pair = c.intMat[idx]
        let sigmaAB = if c.hasTemp: evalInterfacialSigma(pair, ti) else: pair.sigma0
        let cosTh = cos(c.intAng[idx])
        if sigmaAB <= T(0) or abs(cosTh) <= T(1e-12): continue
        var gfx = T(0); var gfy = T(0); var gfz = T(0)
        template accFor(jIdx: int32) =
          let j = int(jIdx)
          if j != i and int(c.phaseId[j]) == beta:
            let rx = xi - (if c.useSlab: c.px[j] else: c.posVec[j].x)
            let ry = yi - (if c.useSlab: c.py[j] else: c.posVec[j].y)
            let rz = zi - (if c.useSlab: c.pz[j] else: c.posVec[j].z)
            let r2 = rx * rx + ry * ry + rz * rz
            if r2 < h2 and r2 > T(1e-24):
              let v0j = c.pMass[j] / c.phases[beta].restDensity
              if c.useSlab:
                let d = T(1) - sqrt(r2) * c.invH
                let gs = c.cGradW * (d * d * d) * v0j
                gfx += rx * gs; gfy += ry * gs; gfz += rz * gs
              else:
                let g = evalGradW(c.kernel, vec3(rx, ry, rz), sqrt(r2)) * v0j
                gfx += g.x; gfy += g.y; gfz += g.z
        if c.useSlab:
          let cnt = int(c.ffCnt[i])
          let base = i * int(c.ffMax)
          let lim = min(cnt, int(c.ffMax))
          for k in 0 ..< lim: accFor(c.ffSlab[base + k])
          if c.ffHasOv and cnt > int(c.ffMax):
            for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accFor(c.ffOvIdx[e])
        else:
          for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accFor(c.ffIdx[e])
        let gfLen = sqrt(gfx * gfx + gfy * gfy + gfz * gfz)
        if gfLen * h >= T(0.05):
          let invGf = T(1) / gfLen
          let nAB = vec3(gfx * invGf, gfy * invGf, gfz * invGf)
          let deltaAB = gfLen / xi1
          fTl = fTl + evalTripleLineYoungForce(volI, sigmaAB, cosTh, deltaAB, xiW, nAB, gw)

    if fTl.x != T(0) or fTl.y != T(0) or fTl.z != T(0):
      c.tlx[i] = fTl.x; c.tly[i] = fTl.y; c.tlz[i] = fTl.z
      let scale = c.dt * invMi
      let nv = c.velVec[i] + fTl * scale
      c.velVec[i] = nv
      if c.useSlab:
        c.vx[i] = nv.x; c.vy[i] = nv.y; c.vz[i] = nv.z

proc applyTripleLineWetting*[T: SomeFloat](
  f: var PbfFluidSystem[T]; dt: T; pool: ptr ForkJoinPool = nil; useSlabOverride: int = -1
) =
  ## Applies Jacobian-exact Triple-Line Continuum Surface Stress (TL-CSS) Young's wetting forces
  ## for both free-surface and multi-phase liquid-liquid-solid triple lines.
  ## Assumes computeSurfaceUnityGrad(..., computeWallGrad = true) has populated surfGrad1, wallGrad, and wallWSum.
  let nf = f.pos.len
  if nf == 0 or dt <= T(0) or not f.hasActiveWetting():
    return
  if f.scratch.tlForceX.len < nf or f.scratch.wallWSum.len < nf:
    f.ensureSurfaceScratch(nf)
  let useSlab =
    if useSlabOverride == 1: true
    elif useSlabOverride == 0: false
    else: f.cfg.useSlabSimd and f.scratch.ffSlab.active and f.cfg.kernelKind == fkWendlandC2 and f.cfg.solverMode == psmJacobi
  if useSlab and f.scratch.velX.len < nf:
    f.ensureFluidScratch()
  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  let nP = f.phases.len
  let hasInt = f.isMultiphase and f.hasInterfacialWetting and nP >= 2 and
               f.interfacialTensionMatrix.len == nP * nP and f.interfacialWettingAngles.len == nP * nP
  var ctx = TlWettingCtx[T](
    n: nf,
    numPhases: nP,
    vol0Single: vol0,
    invMSingle: f.invParticleMass,
    dt: dt,
    h: f.kernel.h, h2: f.kernel.h2, invH: f.kernel.invH, cGradW: f.kernel.cGradW,
    isMultiphase: f.isMultiphase,
    hasInterfacial: hasInt,
    useSlab: useSlab,
    ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
    hasTemp: f.temp.len == nf,
    ffMax: f.scratch.ffSlab.maxSlab,
    kernel: f.kernel,
    singleWet: f.wetting,
    posVec: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    velVec: cast[ptr UncheckedArray[Vec3[T]]](addr f.vel[0]),
    px: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]) else: nil,
    py: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]) else: nil,
    pz: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]) else: nil,
    vx: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.velX[0]) else: nil,
    vy: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.velY[0]) else: nil,
    vz: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.velZ[0]) else: nil,
    pMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    pInvMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pInvMass[0]) else: nil,
    temp: if f.temp.len == nf: cast[ptr UncheckedArray[T]](addr f.temp[0]) else: nil,
    phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if f.isMultiphase and nP > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    intMat: if hasInt: cast[ptr UncheckedArray[InterfacialTensionPairDef[T]]](addr f.interfacialTensionMatrix[0]) else: nil,
    intAng: if hasInt: cast[ptr UncheckedArray[T]](addr f.interfacialWettingAngles[0]) else: nil,
    ffCnt: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]) else: nil,
    ffSlab: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]) else: nil,
    ffOvOff: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]) else: nil,
    ffOvIdx: if useSlab and f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    ffOff: if not useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
    ffIdx: if not useSlab and f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
    g1x: cast[ptr UncheckedArray[T]](addr f.scratch.surfGrad1X[0]),
    g1y: cast[ptr UncheckedArray[T]](addr f.scratch.surfGrad1Y[0]),
    g1z: cast[ptr UncheckedArray[T]](addr f.scratch.surfGrad1Z[0]),
    wgx: cast[ptr UncheckedArray[T]](addr f.scratch.wallGradX[0]),
    wgy: cast[ptr UncheckedArray[T]](addr f.scratch.wallGradY[0]),
    wgz: cast[ptr UncheckedArray[T]](addr f.scratch.wallGradZ[0]),
    wSum: cast[ptr UncheckedArray[T]](addr f.scratch.wallWSum[0]),
    tlx: cast[ptr UncheckedArray[T]](addr f.scratch.tlForceX[0]),
    tly: cast[ptr UncheckedArray[T]](addr f.scratch.tlForceY[0]),
    tlz: cast[ptr UncheckedArray[T]](addr f.scratch.tlForceZ[0]),
    dtWet: dt,
    muSingle: f.cfg.rheology.viscosity,
    useWallVel: f.scratch.wallVelX.len >= nf,
    wvx: if f.scratch.wallVelX.len >= nf: cast[ptr UncheckedArray[T]](addr f.scratch.wallVelX[0]) else: nil,
    wvy: if f.scratch.wallVelX.len >= nf: cast[ptr UncheckedArray[T]](addr f.scratch.wallVelY[0]) else: nil,
    wvz: if f.scratch.wallVelX.len >= nf: cast[ptr UncheckedArray[T]](addr f.scratch.wallVelZ[0]) else: nil,
  )
  if pool != nil:
    pool[].parallelFor(nf, 32, tlWettingWorker[T], addr ctx)
  else:
    tlWettingWorker[T](0, nf, addr ctx)

type
  ThermPcgCtx[T: SomeFloat] = object
    n: int
    dt, invRho0Ref, h2, invH, cGradW, eps2: T
    isMultiphase, useSlab, ffHasOv, hasStaticTherm, sbHasOv: bool
    hasSbTemp, hasSbCondPer, hasSbRobin, hasSbFlux, hasSbNorm: bool
    ffMax, sbMax: int32
    kernel: FluidKernel[T]
    mSingle, rho0Single, sbCond, invXiWallFlux, invXiWallFluxIso: T
    singleTherm: ThermalPhaseDef[T]
    hasSurfBc: bool
    singleSurfBc: ThermalSurfaceBcDef[T]
    surfDelta: ptr UncheckedArray[T]
    px, py, pz: ptr UncheckedArray[T]
    rho, pMass, cEff, tStar, h0, hCur: ptr UncheckedArray[T]
    inX, outX, rhs, diag: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    sbx, sby, sbz, sbPsi, sbTemp: ptr UncheckedArray[T]
    sbCondPer, sbRobinH, sbImposedFlux: ptr UncheckedArray[T]
    sbNorm: ptr UncheckedArray[Vec3[T]]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    sbOff, sbIdx: ptr UncheckedArray[int32]
    # Slice 28: P1/Rosseland participating-media fluid-fluid diffusion
    hasP1: bool
    p1Brute: bool
    singleBetaPM: ParticipatingMediaDef[T]
    # Slice 29: 3-phase boiling, Nukiyama static wall, Ranz-Marshall condensation, vapor optical
    hasBoiling, hasCond, hasVaporOpt: bool
    singleBoil: NukiyamaBoilingDef[T]
    singleVP: VaporPlumeDef[T]
    singleVO: VaporOpticalDef[T]
    vel: ptr UncheckedArray[Vec3[T]]
    vaporFrac: ptr UncheckedArray[T]
    # Slice 31: NCG condensation suppression (gasFrac nil when inactive)
    gasFrac: ptr UncheckedArray[T]
    combHeatJ: ptr UncheckedArray[T]
    singleNcg: NcgMixtureDef[T]
    # Slice 35: porous soot-fouling wall conductive thermal resistance
    hasWallSootThermal: bool
    singleWallSootTh: SootFoulingThermalDef[T]
    sbFoulVol: ptr UncheckedArray[T]

  ThermDotCtx[T: SomeFloat] = object
    a, b: ptr UncheckedArray[T]
    n: int
    chunkSums: ptr UncheckedArray[T]

func thermWallAreaEff[T: SomeFloat](
  ctx: ptr ThermPcgCtx[T]; b: int; vi, vb, dx, dy, dz, r2, negWpor: T
): T {.inline.} =
  if ctx.hasSbNorm:
    let nb = ctx.sbNorm[b]
    if nb.x * nb.x + nb.y * nb.y + nb.z * nb.z > T(1e-12):
      let dotN = dx * nb.x + dy * nb.y + dz * nb.z
      if dotN > T(0):
        return ctx.invXiWallFlux * vi * vb * negWpor * dotN
      return T(0)
  ctx.invXiWallFluxIso * vi * vb * negWpor * sqrt(r2)

func thermWPrimeOverR[T: SomeFloat](ctx: ptr ThermPcgCtx[T]; r2: T): T {.inline.} =
  if ctx.kernel.kind == fkWendlandC2:
    let q = sqrt(r2) * ctx.invH
    let omq = T(1) - q
    ctx.cGradW * omq * omq * omq
  else:
    let r = sqrt(r2)
    let g = evalGradW(ctx.kernel, vec3(r, T(0), T(0)), r)
    g.x / r

func thermVaporFracOf[T: SomeFloat](ctx: ptr ThermPcgCtx[T]; i: int): T {.inline.} =
  if ctx.vaporFrac != nil:
    ctx.vaporFrac[i]
  else:
    let tp = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].thermal else: ctx.singleTherm
    if hasBoilingPhase(tp): evalEnthalpyState3Phase(tp, ctx.h0[i]).vaporFrac else: T(0)

func thermBetaOf[T: SomeFloat](ctx: ptr ThermPcgCtx[T]; i: int): T {.inline.} =
  ## Slice 28/29: Rosseland extinction beta_R of particle i (supports vapor-optical beta(alpha_v)).
  let vo = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].vaporOptical else: ctx.singleVO
  if vo.enabled:
    let vp = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].vaporPlume else: ctx.singleVP
    let fv = thermVaporFracOf(ctx, i)
    let aV = evalVoidFraction(fv, vp.rhoL, vp.rhoV, vp.slipRatio)
    return evalVaporOpticalBeta(vo, aV)
  let pm = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].participatingMedia else: ctx.singleBetaPM
  if not hasParticipatingP1(pm): return T(0)
  if pm.extinctionBeta > T(0): pm.extinctionBeta
  elif pm.absorptionKappa > T(0) or pm.scatteringSigma > T(0):
    evalTransportBeta(pm.absorptionKappa, pm.scatteringSigma, pm.asymmetryG)
  else: T(0)

func thermFluxLimOf[T: SomeFloat](ctx: ptr ThermPcgCtx[T]; i, j: int): bool {.inline.} =
  let pmI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].participatingMedia else: ctx.singleBetaPM
  let pmJ = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].participatingMedia else: ctx.singleBetaPM
  let voI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].vaporOptical else: ctx.singleVO
  let voJ = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].vaporOptical else: ctx.singleVO
  pmI.enableFluxLimiter or pmJ.enableFluxLimiter or voI.enableFluxLimiter or voJ.enableFluxLimiter

proc thermDotChunkWorker[T: SomeFloat](startChunk, endChunk: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ThermDotCtx[T]](rawCtx)
  for ch in startChunk ..< endChunk:
    let s = ch * 64
    let e = min(s + 64, c.n)
    var acc = T(0)
    for i in s ..< e:
      acc += c.a[i] * c.b[i]
    c.chunkSums[ch] = acc

proc thermDetDot[T: SomeFloat](
  a, b: openArray[T]; n: int; chunkSums: var seq[T]; pool: ptr ForkJoinPool
): T =
  if n <= 0: return T(0)
  let nChunks = (n + 63) div 64
  if chunkSums.len < nChunks: chunkSums.setLen(nChunks)
  var ctx = ThermDotCtx[T](
    a: cast[ptr UncheckedArray[T]](unsafeAddr a[0]),
    b: cast[ptr UncheckedArray[T]](unsafeAddr b[0]),
    n: n,
    chunkSums: cast[ptr UncheckedArray[T]](addr chunkSums[0]),
  )
  if pool != nil and nChunks > 1:
    pool[].parallelFor(nChunks, 1, thermDotChunkWorker[T], addr ctx)
  else:
    thermDotChunkWorker[T](0, nChunks, addr ctx)
  var total = T(0)
  for ch in 0 ..< nChunks:
    total += chunkSums[ch]
  total

proc thermBuildRhsDiagWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr ThermPcgCtx[T]](rawCtx)
  let h2 = ctx.h2; let eps2 = ctx.eps2; let dt = ctx.dt
  for i in startIdx ..< endIdx:
    let mi = if ctx.isMultiphase: ctx.pMass[i] else: ctx.mSingle
    let rho0i = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].restDensity else: ctx.rho0Single
    let rhoi = (if ctx.rho[i] > T(0): max(ctx.rho[i], T(0.25) * rho0i) else: rho0i)
    let vi = mi / rhoi
    let tpI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].thermal else: ctx.singleTherm
    let fvI = if ctx.hasBoiling or ctx.hasCond: thermVaporFracOf(ctx, i) else: T(0)
    let ki = if tpI.enabled: (if ctx.hasBoiling: evalPhaseConductivity3Phase(tpI, fvI) else: tpI.conductivity) else: T(0)
    let vpI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].vaporPlume else: ctx.singleVP
    let xi = ctx.px[i]; let yi = ctx.py[i]; let zi = ctx.pz[i]
    let ti = ctx.tStar[i]
    var dAcc = mi * ctx.cEff[i]
    var bAcc = -mi * (ctx.hCur[i] - ctx.h0[i])
    if ctx.combHeatJ != nil:
      bAcc += ctx.combHeatJ[i]

    if ki > T(0) or (ctx.hasCond and vpI.enableCondensation):
      template accFluid(jIdx: int32) =
        let j = int(jIdx)
        if j != i:
          let tpJ = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].thermal else: ctx.singleTherm
          let fvJ = if ctx.hasBoiling or ctx.hasCond: thermVaporFracOf(ctx, j) else: T(0)
          let kj = if tpJ.enabled: (if ctx.hasBoiling: evalPhaseConductivity3Phase(tpJ, fvJ) else: tpJ.conductivity) else: T(0)
          if (ki > T(0) and kj > T(0)) or (ctx.hasCond and vpI.enableCondensation):
            let dx = xi - ctx.px[j]; let dy = yi - ctx.py[j]; let dz = zi - ctx.pz[j]
            let r2 = dx * dx + dy * dy + dz * dz
            if r2 < h2 and r2 > T(1e-24):
              let mj = if ctx.isMultiphase: ctx.pMass[j] else: ctx.mSingle
              let rho0j = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].restDensity else: ctx.rho0Single
              let vj = mj / (if ctx.rho[j] > T(0): max(ctx.rho[j], T(0.25) * rho0j) else: rho0j)
              var gij = T(0)
              if ki > T(0) and kj > T(0):
                gij += vi * vj * clearyConductance(ki, kj) * (-thermWPrimeOverR(ctx, r2)) * r2 / (r2 + eps2)
              if ctx.hasCond and vpI.enableCondensation:
                let uRel = if ctx.vel != nil: length(ctx.vel[i] - ctx.vel[j]) else: T(0)
                if ctx.gasFrac != nil:
                  let ncgI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].ncg else: ctx.singleNcg
                  gij += evalPairCondConductance(vpI, ncgI, fvI, fvJ, ctx.gasFrac[i], ctx.gasFrac[j],
                    ctx.tStar[i], ctx.tStar[j], vi, vj, uRel)
                else:
                  gij += evalRanzMarshallCondConductance(vpI, fvI, fvJ, vi, vj, uRel)
              let dtG = dt * gij
              dAcc += dtG
              bAcc -= dtG * (ti - ctx.tStar[j])

      if ctx.useSlab:
        let cnt = int(ctx.ffCnt[i])
        let base = i * int(ctx.ffMax)
        let lim = min(cnt, int(ctx.ffMax))
        for k in 0 ..< lim: accFluid(ctx.ffSlab[base + k])
        if ctx.ffHasOv and cnt > int(ctx.ffMax):
          for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accFluid(ctx.ffOvIdx[e])
      else:
        for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accFluid(ctx.ffIdx[e])

    if ctx.hasP1:
      let betaI = thermBetaOf(ctx, i)
      template accP1(jIdx: int32) =
        let j = int(jIdx)
        if j != i:
          let dx = xi - ctx.px[j]; let dy = yi - ctx.py[j]; let dz = zi - ctx.pz[j]
          let r2 = dx * dx + dy * dy + dz * dz
          if r2 < h2 and r2 > T(1e-24):
            let mj = if ctx.isMultiphase: ctx.pMass[j] else: ctx.mSingle
            let rho0j = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].restDensity else: ctx.rho0Single
            let vj = mj / (if ctx.rho[j] > T(0): max(ctx.rho[j], T(0.25) * rho0j) else: rho0j)
            let tj = ctx.tStar[j]
            let betaSum = betaI + thermBetaOf(ctx, j)
            if betaSum > T(0):
              let wDiffRaw = vi * vj * (T(8.0/3.0) / betaSum) * (-thermWPrimeOverR(ctx, r2)) * r2 / (r2 + eps2)
              let wDiff = evalFluxLimitedP1Weight(wDiffRaw, vi, vj, thermFluxLimOf(ctx, i, j))
              let tMax = max(ti, tj)
              dAcc += dt * T(4) * T(StefanBoltzmannSigma) * wDiff * tMax * tMax * tMax
              bAcc -= dt * T(StefanBoltzmannSigma) * wDiff * diffT4Factored(ti, tj)
      if ctx.p1Brute:
        for j in 0 ..< ctx.n: accP1(int32(j))
      elif ctx.useSlab:
        let cnt = int(ctx.ffCnt[i])
        let base = i * int(ctx.ffMax)
        let lim = min(cnt, int(ctx.ffMax))
        for k in 0 ..< lim: accP1(ctx.ffSlab[base + k])
        if ctx.ffHasOv and cnt > int(ctx.ffMax):
          for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accP1(ctx.ffOvIdx[e])
      else:
        for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accP1(ctx.ffIdx[e])

    if ctx.hasStaticTherm and tpI.enabled:
      template accWall(bIdx: int32) =
        let b = int(bIdx)
        let dx = xi - ctx.sbx[b]; let dy = yi - ctx.sby[b]; let dz = zi - ctx.sbz[b]
        let r2 = dx * dx + dy * dy + dz * dz
        if r2 < h2 and r2 > T(1e-24):
          let vb = ctx.sbPsi[b] * ctx.invRho0Ref
          let negWpor = -thermWPrimeOverR(ctx, r2)
          let kb = if ctx.hasSbCondPer: ctx.sbCondPer[b] else: ctx.sbCond
          let hb = if ctx.hasSbRobin: ctx.sbRobinH[b] else: T(0)
          let qb = if ctx.hasSbFlux: ctx.sbImposedFlux[b] else: T(0)
          let boilI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].boiling else: ctx.singleBoil
          let useWallBoil = ctx.hasBoiling and boilI.enabled and ctx.hasSbTemp and ctx.sbTemp[b] > boilI.tSat
          let hasFoulB = ctx.hasWallSootThermal and ctx.sbFoulVol != nil and ctx.sbFoulVol[b] > T(0)
          let aEff = if hb > T(0) or qb != T(0) or useWallBoil or hasFoulB: thermWallAreaEff(ctx, b, vi, vb, dx, dy, dz, r2, negWpor) else: T(0)
          if useWallBoil and aEff > T(0):
            let (qBoil, hMaj, _) = evalNukiyamaFluxAndMajorant(boilI, ctx.sbTemp[b])
            dAcc += dt * aEff * hMaj
            bAcc += dt * aEff * qBoil
          elif ctx.hasSbTemp and ki > T(0) and (kb > T(0) or hb > T(0)):
            let gBase = vi * vb * negWpor * r2 / (r2 + eps2)
            let gClean = evalRobinWallConductance(ki, kb, hb, aEff, gBase)
            var gEff = gClean
            if hasFoulB and aEff > T(0):
              let sfCfg = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].wallSootThermal else: ctx.singleWallSootTh
              if sfCfg.enabled:
                let aPatch = T(pow(max(float64(vb), 1e-18), 2.0 / 3.0))
                let deltaCake = evalCakeThicknessFromSolidVol(ctx.sbFoulVol[b], aPatch, sfCfg.porosity)
                let kSoot = evalSootDepositConductivity(sfCfg, T(0.5) * (ti + ctx.sbTemp[b]))
                gEff = evalFouledRobinWallConductance(gClean, aEff, deltaCake / kSoot)
            let dtG = dt * gEff
            dAcc += dtG
            bAcc -= dtG * (ti - ctx.sbTemp[b])
          if qb != T(0) and aEff > T(0):
            bAcc += dt * evalWallImposedFluxPower(qb, aEff)
      if ctx.useSlab:
        let scnt = int(ctx.sbCnt[i])
        let sbase = i * int(ctx.sbMax)
        let slim = min(scnt, int(ctx.sbMax))
        for k in 0 ..< slim: accWall(ctx.sbSlab[sbase + k])
        if ctx.sbHasOv and scnt > int(ctx.sbMax):
          for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): accWall(ctx.sbOvIdx[e])
      else:
        for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): accWall(ctx.sbIdx[e])

    if ctx.hasSurfBc:
      let sbc = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].thermalSurfaceBc else: ctx.singleSurfBc
      if sbc.enabled:
        let di = ctx.surfDelta[i]
        if di > T(0):
          let dtVd = dt * (mi / rho0i) * di
          let (qSurf, dqNeg) = evalSurfaceHeatFluxJac(sbc, ti)
          dAcc += dtVd * dqNeg
          bAcc += dtVd * qSurf

    ctx.diag[i] = max(dAcc, T(1e-30))
    ctx.rhs[i] = bAcc

proc thermSpmvWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr ThermPcgCtx[T]](rawCtx)
  let h2 = ctx.h2; let eps2 = ctx.eps2; let dt = ctx.dt
  for i in startIdx ..< endIdx:
    let mi = if ctx.isMultiphase: ctx.pMass[i] else: ctx.mSingle
    let rho0i = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].restDensity else: ctx.rho0Single
    let rhoi = (if ctx.rho[i] > T(0): max(ctx.rho[i], T(0.25) * rho0i) else: rho0i)
    let vi = mi / rhoi
    let tpI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].thermal else: ctx.singleTherm
    let fvI = if ctx.hasBoiling or ctx.hasCond: thermVaporFracOf(ctx, i) else: T(0)
    let ki = if tpI.enabled: (if ctx.hasBoiling: evalPhaseConductivity3Phase(tpI, fvI) else: tpI.conductivity) else: T(0)
    let vpI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].vaporPlume else: ctx.singleVP
    let xi = ctx.px[i]; let yi = ctx.py[i]; let zi = ctx.pz[i]
    let ui = ctx.inX[i]
    var ax = mi * ctx.cEff[i] * ui

    if ki > T(0) or (ctx.hasCond and vpI.enableCondensation):
      template accFluid(jIdx: int32) =
        let j = int(jIdx)
        if j != i:
          let tpJ = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].thermal else: ctx.singleTherm
          let fvJ = if ctx.hasBoiling or ctx.hasCond: thermVaporFracOf(ctx, j) else: T(0)
          let kj = if tpJ.enabled: (if ctx.hasBoiling: evalPhaseConductivity3Phase(tpJ, fvJ) else: tpJ.conductivity) else: T(0)
          if (ki > T(0) and kj > T(0)) or (ctx.hasCond and vpI.enableCondensation):
            let dx = xi - ctx.px[j]; let dy = yi - ctx.py[j]; let dz = zi - ctx.pz[j]
            let r2 = dx * dx + dy * dy + dz * dz
            if r2 < h2 and r2 > T(1e-24):
              let mj = if ctx.isMultiphase: ctx.pMass[j] else: ctx.mSingle
              let rho0j = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].restDensity else: ctx.rho0Single
              let vj = mj / (if ctx.rho[j] > T(0): max(ctx.rho[j], T(0.25) * rho0j) else: rho0j)
              var gij = T(0)
              if ki > T(0) and kj > T(0):
                gij += vi * vj * clearyConductance(ki, kj) * (-thermWPrimeOverR(ctx, r2)) * r2 / (r2 + eps2)
              if ctx.hasCond and vpI.enableCondensation:
                let uRel = if ctx.vel != nil: length(ctx.vel[i] - ctx.vel[j]) else: T(0)
                if ctx.gasFrac != nil:
                  let ncgI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].ncg else: ctx.singleNcg
                  gij += evalPairCondConductance(vpI, ncgI, fvI, fvJ, ctx.gasFrac[i], ctx.gasFrac[j],
                    ctx.tStar[i], ctx.tStar[j], vi, vj, uRel)
                else:
                  gij += evalRanzMarshallCondConductance(vpI, fvI, fvJ, vi, vj, uRel)
              ax += dt * gij * (ui - ctx.inX[j])

      if ctx.useSlab:
        let cnt = int(ctx.ffCnt[i])
        let base = i * int(ctx.ffMax)
        let lim = min(cnt, int(ctx.ffMax))
        for k in 0 ..< lim: accFluid(ctx.ffSlab[base + k])
        if ctx.ffHasOv and cnt > int(ctx.ffMax):
          for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accFluid(ctx.ffOvIdx[e])
      else:
        for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accFluid(ctx.ffIdx[e])

      if ctx.hasStaticTherm and ctx.hasSbTemp:
        template accWall(bIdx: int32) =
          let b = int(bIdx)
          let boilI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].boiling else: ctx.singleBoil
          let useWallBoil = ctx.hasBoiling and boilI.enabled and ctx.hasSbTemp and ctx.sbTemp[b] > boilI.tSat
          let kb = if ctx.hasSbCondPer: ctx.sbCondPer[b] else: ctx.sbCond
          let hb = if ctx.hasSbRobin: ctx.sbRobinH[b] else: T(0)
          if useWallBoil or kb > T(0) or hb > T(0):
            let dx = xi - ctx.sbx[b]; let dy = yi - ctx.sby[b]; let dz = zi - ctx.sbz[b]
            let r2 = dx * dx + dy * dy + dz * dz
            if r2 < h2 and r2 > T(1e-24):
              let vb = ctx.sbPsi[b] * ctx.invRho0Ref
              let negWpor = -thermWPrimeOverR(ctx, r2)
              let hasFoulB = ctx.hasWallSootThermal and ctx.sbFoulVol != nil and ctx.sbFoulVol[b] > T(0)
              let aEff = if hb > T(0) or useWallBoil or hasFoulB: thermWallAreaEff(ctx, b, vi, vb, dx, dy, dz, r2, negWpor) else: T(0)
              if useWallBoil and aEff > T(0):
                let (_, hMaj, _) = evalNukiyamaFluxAndMajorant(boilI, ctx.sbTemp[b])
                ax += dt * aEff * hMaj * ui
              elif ki > T(0) and (kb > T(0) or hb > T(0)):
                let gBase = vi * vb * negWpor * r2 / (r2 + eps2)
                let gClean = evalRobinWallConductance(ki, kb, hb, aEff, gBase)
                var gEff = gClean
                if hasFoulB and aEff > T(0):
                  let sfCfg = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].wallSootThermal else: ctx.singleWallSootTh
                  if sfCfg.enabled:
                    let aPatch = T(pow(max(float64(vb), 1e-18), 2.0 / 3.0))
                    let deltaCake = evalCakeThicknessFromSolidVol(ctx.sbFoulVol[b], aPatch, sfCfg.porosity)
                    let kSoot = evalSootDepositConductivity(sfCfg, T(0.5) * (ctx.tStar[i] + ctx.sbTemp[b]))
                    gEff = evalFouledRobinWallConductance(gClean, aEff, deltaCake / kSoot)
                ax += dt * gEff * ui
        if ctx.useSlab:
          let scnt = int(ctx.sbCnt[i])
          let sbase = i * int(ctx.sbMax)
          let slim = min(scnt, int(ctx.sbMax))
          for k in 0 ..< slim: accWall(ctx.sbSlab[sbase + k])
          if ctx.sbHasOv and scnt > int(ctx.sbMax):
            for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): accWall(ctx.sbOvIdx[e])
        else:
          for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): accWall(ctx.sbIdx[e])

    if ctx.hasP1:
      let betaI = thermBetaOf(ctx, i)
      let ti = ctx.tStar[i]
      template accP1(jIdx: int32) =
        let j = int(jIdx)
        if j != i:
          let dx = xi - ctx.px[j]; let dy = yi - ctx.py[j]; let dz = zi - ctx.pz[j]
          let r2 = dx * dx + dy * dy + dz * dz
          if r2 < h2 and r2 > T(1e-24):
            let mj = if ctx.isMultiphase: ctx.pMass[j] else: ctx.mSingle
            let rho0j = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].restDensity else: ctx.rho0Single
            let vj = mj / (if ctx.rho[j] > T(0): max(ctx.rho[j], T(0.25) * rho0j) else: rho0j)
            let tj = ctx.tStar[j]
            let betaSum = betaI + thermBetaOf(ctx, j)
            if betaSum > T(0):
              let wDiffRaw = vi * vj * (T(8.0/3.0) / betaSum) * (-thermWPrimeOverR(ctx, r2)) * r2 / (r2 + eps2)
              let wDiff = evalFluxLimitedP1Weight(wDiffRaw, vi, vj, thermFluxLimOf(ctx, i, j))
              let tMax = max(ti, tj)
              ax += dt * T(4) * T(StefanBoltzmannSigma) * wDiff * tMax * tMax * tMax * (ui - ctx.inX[j])
      if ctx.p1Brute:
        for j in 0 ..< ctx.n: accP1(int32(j))
      elif ctx.useSlab:
        let cnt = int(ctx.ffCnt[i])
        let base = i * int(ctx.ffMax)
        let lim = min(cnt, int(ctx.ffMax))
        for k in 0 ..< lim: accP1(ctx.ffSlab[base + k])
        if ctx.ffHasOv and cnt > int(ctx.ffMax):
          for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accP1(ctx.ffOvIdx[e])
      else:
        for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accP1(ctx.ffIdx[e])

    if ctx.hasSurfBc:
      let sbc = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].thermalSurfaceBc else: ctx.singleSurfBc
      if sbc.enabled:
        let di = ctx.surfDelta[i]
        if di > T(0):
          let dtVd = dt * (mi / rho0i) * di
          let (_, dqNeg) = evalSurfaceHeatFluxJac(sbc, ctx.tStar[i])
          ax += dtVd * dqNeg * ui

    ctx.outX[i] = ax

proc thermConservFluxWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  ## Conservative enthalpy update: H_i^{new} = H_i^n - (dt / m_i) * sum_j G_ij (T_i^* - T_j^*)
  let ctx = cast[ptr ThermPcgCtx[T]](rawCtx)
  let h2 = ctx.h2; let eps2 = ctx.eps2; let dt = ctx.dt
  for i in startIdx ..< endIdx:
    let mi = if ctx.isMultiphase: ctx.pMass[i] else: ctx.mSingle
    let rho0i = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].restDensity else: ctx.rho0Single
    let rhoi = (if ctx.rho[i] > T(0): max(ctx.rho[i], T(0.25) * rho0i) else: rho0i)
    let vi = mi / rhoi
    let tpI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].thermal else: ctx.singleTherm
    let fvI = if ctx.hasBoiling or ctx.hasCond: thermVaporFracOf(ctx, i) else: T(0)
    let ki = if tpI.enabled: (if ctx.hasBoiling: evalPhaseConductivity3Phase(tpI, fvI) else: tpI.conductivity) else: T(0)
    let vpI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].vaporPlume else: ctx.singleVP
    let xi = ctx.px[i]; let yi = ctx.py[i]; let zi = ctx.pz[i]
    let ti = ctx.tStar[i]
    var qOut = T(0)

    if ki > T(0) or (ctx.hasCond and vpI.enableCondensation):
      template accFluid(jIdx: int32) =
        let j = int(jIdx)
        if j != i:
          let tpJ = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].thermal else: ctx.singleTherm
          let fvJ = if ctx.hasBoiling or ctx.hasCond: thermVaporFracOf(ctx, j) else: T(0)
          let kj = if tpJ.enabled: (if ctx.hasBoiling: evalPhaseConductivity3Phase(tpJ, fvJ) else: tpJ.conductivity) else: T(0)
          if (ki > T(0) and kj > T(0)) or (ctx.hasCond and vpI.enableCondensation):
            let dx = xi - ctx.px[j]; let dy = yi - ctx.py[j]; let dz = zi - ctx.pz[j]
            let r2 = dx * dx + dy * dy + dz * dz
            if r2 < h2 and r2 > T(1e-24):
              let mj = if ctx.isMultiphase: ctx.pMass[j] else: ctx.mSingle
              let rho0j = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].restDensity else: ctx.rho0Single
              let vj = mj / (if ctx.rho[j] > T(0): max(ctx.rho[j], T(0.25) * rho0j) else: rho0j)
              var gij = T(0)
              if ki > T(0) and kj > T(0):
                gij += vi * vj * clearyConductance(ki, kj) * (-thermWPrimeOverR(ctx, r2)) * r2 / (r2 + eps2)
              if ctx.hasCond and vpI.enableCondensation:
                let uRel = if ctx.vel != nil: length(ctx.vel[i] - ctx.vel[j]) else: T(0)
                if ctx.gasFrac != nil:
                  let ncgI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].ncg else: ctx.singleNcg
                  gij += evalPairCondConductance(vpI, ncgI, fvI, fvJ, ctx.gasFrac[i], ctx.gasFrac[j],
                    ctx.tStar[i], ctx.tStar[j], vi, vj, uRel)
                else:
                  gij += evalRanzMarshallCondConductance(vpI, fvI, fvJ, vi, vj, uRel)
              qOut += dt * gij * (ti - ctx.tStar[j])

      if ctx.useSlab:
        let cnt = int(ctx.ffCnt[i])
        let base = i * int(ctx.ffMax)
        let lim = min(cnt, int(ctx.ffMax))
        for k in 0 ..< lim: accFluid(ctx.ffSlab[base + k])
        if ctx.ffHasOv and cnt > int(ctx.ffMax):
          for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accFluid(ctx.ffOvIdx[e])
      else:
        for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accFluid(ctx.ffIdx[e])

    if ctx.hasP1:
      let betaI = thermBetaOf(ctx, i)
      template accP1(jIdx: int32) =
        let j = int(jIdx)
        if j != i:
          let dx = xi - ctx.px[j]; let dy = yi - ctx.py[j]; let dz = zi - ctx.pz[j]
          let r2 = dx * dx + dy * dy + dz * dz
          if r2 < h2 and r2 > T(1e-24):
            let mj = if ctx.isMultiphase: ctx.pMass[j] else: ctx.mSingle
            let rho0j = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[j])].restDensity else: ctx.rho0Single
            let vj = mj / (if ctx.rho[j] > T(0): max(ctx.rho[j], T(0.25) * rho0j) else: rho0j)
            let tj = ctx.tStar[j]
            let betaSum = betaI + thermBetaOf(ctx, j)
            if betaSum > T(0):
              let wDiffRaw = vi * vj * (T(8.0/3.0) / betaSum) * (-thermWPrimeOverR(ctx, r2)) * r2 / (r2 + eps2)
              let wDiff = evalFluxLimitedP1Weight(wDiffRaw, vi, vj, thermFluxLimOf(ctx, i, j))
              qOut += dt * T(StefanBoltzmannSigma) * wDiff * diffT4Factored(ti, tj)
      if ctx.p1Brute:
        for j in 0 ..< ctx.n: accP1(int32(j))
      elif ctx.useSlab:
        let cnt = int(ctx.ffCnt[i])
        let base = i * int(ctx.ffMax)
        let lim = min(cnt, int(ctx.ffMax))
        for k in 0 ..< lim: accP1(ctx.ffSlab[base + k])
        if ctx.ffHasOv and cnt > int(ctx.ffMax):
          for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accP1(ctx.ffOvIdx[e])
      else:
        for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accP1(ctx.ffIdx[e])

    if ctx.hasStaticTherm and tpI.enabled:
      template accWall(bIdx: int32) =
        let b = int(bIdx)
        let dx = xi - ctx.sbx[b]; let dy = yi - ctx.sby[b]; let dz = zi - ctx.sbz[b]
        let r2 = dx * dx + dy * dy + dz * dz
        if r2 < h2 and r2 > T(1e-24):
          let vb = ctx.sbPsi[b] * ctx.invRho0Ref
          let negWpor = -thermWPrimeOverR(ctx, r2)
          let kb = if ctx.hasSbCondPer: ctx.sbCondPer[b] else: ctx.sbCond
          let hb = if ctx.hasSbRobin: ctx.sbRobinH[b] else: T(0)
          let qb = if ctx.hasSbFlux: ctx.sbImposedFlux[b] else: T(0)
          let boilI = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].boiling else: ctx.singleBoil
          let useWallBoil = ctx.hasBoiling and boilI.enabled and ctx.hasSbTemp and ctx.sbTemp[b] > boilI.tSat
          let hasFoulB = ctx.hasWallSootThermal and ctx.sbFoulVol != nil and ctx.sbFoulVol[b] > T(0)
          let aEff = if hb > T(0) or qb != T(0) or useWallBoil or hasFoulB: thermWallAreaEff(ctx, b, vi, vb, dx, dy, dz, r2, negWpor) else: T(0)
          if useWallBoil and aEff > T(0):
            let (qBoil, _, _) = evalNukiyamaFluxAndMajorant(boilI, ctx.sbTemp[b])
            qOut -= dt * aEff * qBoil
          elif ctx.hasSbTemp and ki > T(0) and (kb > T(0) or hb > T(0)):
            let gBase = vi * vb * negWpor * r2 / (r2 + eps2)
            let gClean = evalRobinWallConductance(ki, kb, hb, aEff, gBase)
            var gEff = gClean
            if hasFoulB and aEff > T(0):
              let sfCfg = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].wallSootThermal else: ctx.singleWallSootTh
              if sfCfg.enabled:
                let aPatch = T(pow(max(float64(vb), 1e-18), 2.0 / 3.0))
                let deltaCake = evalCakeThicknessFromSolidVol(ctx.sbFoulVol[b], aPatch, sfCfg.porosity)
                let kSoot = evalSootDepositConductivity(sfCfg, T(0.5) * (ti + ctx.sbTemp[b]))
                gEff = evalFouledRobinWallConductance(gClean, aEff, deltaCake / kSoot)
            qOut += dt * gEff * (ti - ctx.sbTemp[b])
          if qb != T(0) and aEff > T(0):
            qOut -= dt * evalWallImposedFluxPower(qb, aEff)
      if ctx.useSlab:
        let scnt = int(ctx.sbCnt[i])
        let sbase = i * int(ctx.sbMax)
        let slim = min(scnt, int(ctx.sbMax))
        for k in 0 ..< slim: accWall(ctx.sbSlab[sbase + k])
        if ctx.sbHasOv and scnt > int(ctx.sbMax):
          for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): accWall(ctx.sbOvIdx[e])
      else:
        for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): accWall(ctx.sbIdx[e])

    if ctx.hasSurfBc:
      let sbc = if ctx.isMultiphase: ctx.phases[int(ctx.phaseId[i])].thermalSurfaceBc else: ctx.singleSurfBc
      if sbc.enabled:
        let di = ctx.surfDelta[i]
        if di > T(0):
          let dtVd = dt * (mi / rho0i) * di
          qOut -= dtVd * evalSurfaceHeatFlux(sbc, ti)

    if ctx.combHeatJ != nil:
      qOut -= ctx.combHeatJ[i]
    ctx.rhs[i] = ctx.h0[i] - qOut / max(mi, T(1e-30))

proc applyThermalImplicitPcg*[T: SomeFloat](
  f: var PbfFluidSystem[T]; subDt: T; useSlab: bool; pool: ptr ForkJoinPool
): int =
  ## Runs Cleary & Monaghan (1999) harmonic-mean SPH thermal conduction in increment form
  ## (dT-PCG, eliminating float32 Kelvin-offset stalling) with Voller & Prakash (1987)
  ## conservative Newton-Picard latent-heat enthalpy updates when latentHeat > 0.
  let nf = f.pos.len
  if nf == 0 or subDt <= T(0) or not f.hasActiveThermal():
    return 0
  if f.temp.len != nf or f.enthalpy.len != nf or f.liquidFrac.len != nf:
    let tDef = if f.isMultiphase and f.phases.len > 0: f.phases[0].thermal.tRef else: f.cfg.thermal.tRef
    f.initThermalState(tDef)
  let nc = (nf + 63) div 64
  if f.scratch.thermB.len < nf or f.scratch.pcgChunkSums.len < nc:
    f.ensureThermalScratch(nf)

  var hasLatent = false
  if f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].thermal.enabled and f.phases[p].thermal.latentHeat > T(0) and
         f.phases[p].thermal.tLiquidus > f.phases[p].thermal.tSolidus:
        hasLatent = true
        break
  else:
    hasLatent = f.cfg.thermal.latentHeat > T(0) and f.cfg.thermal.tLiquidus > f.cfg.thermal.tSolidus

  let hasBoiling = f.hasActiveBoiling()
  let hasCond = f.hasActiveCondensation()
  let hasVaporOpt = f.hasActiveVaporOptical()
  if (hasBoiling or hasCond or hasVaporOpt) and f.vaporFrac.len != nf:
    f.vaporFrac.setLen(nf)
  for i in 0 ..< nf:
    f.scratch.predX[i] = f.pos[i].x
    f.scratch.predY[i] = f.pos[i].y
    f.scratch.predZ[i] = f.pos[i].z
    f.scratch.thermH0[i] = f.enthalpy[i]
    f.scratch.thermHCur[i] = f.enthalpy[i]
    f.scratch.thermTStar[i] = f.temp[i]
    let tp = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
    if hasBoilingPhase(tp):
      let st3 = evalEnthalpyState3Phase(tp, f.enthalpy[i])
      f.scratch.thermCeFF[i] = st3.dH_dT
      f.scratch.thermTStar[i] = st3.temp
    else:
      let st = evalEnthalpyState(tp, f.enthalpy[i])
      f.scratch.thermCeFF[i] = st.dH_dT

  let ns = f.staticBoundaryPos.len
  let hasSbTemp = ns > 0 and f.staticBoundaryTemp.len == ns
  let hasSbCondPer = ns > 0 and f.staticBoundaryConductivityPerParticle.len == ns
  let hasSbRobin = ns > 0 and f.staticBoundaryRobinH.len == ns
  let hasSbFlux = ns > 0 and f.staticBoundaryImposedFlux.len == ns
  let hasSbNorm = ns > 0 and f.staticBoundaryNormal.len == ns
  let hasStaticTherm =
    ns > 0 and (
      (hasSbTemp and (f.staticBoundaryConductivity > T(0) or hasSbCondPer or hasSbRobin)) or
      hasSbFlux
    )
  let xiFlux = if f.xiWallFlux > T(0): f.xiWallFlux else: T(XiWallFluxDirectedWendlandC2)
  let xiFluxIso = if f.xiWallFluxIso > T(0): f.xiWallFluxIso else: T(XiWallFluxIsotropicWendlandC2)
  let hasSurfBc = f.hasActiveThermalSurfaceBc()
  if hasSurfBc and f.scratch.surfDelta.len < nf:
    f.ensureSurfaceScratch(nf)
  let hasRad = f.hasActiveRadiation() or hasVaporOpt
  let hasP1 = f.hasActiveP1Diffusion() or hasVaporOpt
  var p1Brute = false
  if hasP1:
    # Use the fluid neighbor lists when they have been built; otherwise brute-force pairs.
    var anyNbr = false
    if useSlab and f.scratch.ffSlab.active and f.scratch.ffSlab.counts.len >= nf:
      for i in 0 ..< nf:
        if f.scratch.ffSlab.counts[i] > 0: anyNbr = true; break
    elif f.scratch.ffOff.len == nf + 1:
      anyNbr = f.scratch.ffOff[nf] > 0
    p1Brute = not anyNbr
  let needsPicard = hasLatent or hasRad or hasBoiling or hasCond
  let maxPicard =
    if hasBoiling: max(24, f.cfg.thermalPicardIters)
    elif hasRad or hasCond: max(16, f.cfg.thermalPicardIters)
    elif hasLatent: max(1, f.cfg.thermalPicardIters)
    else: 1
  let maxIters = max(1, f.cfg.thermalMaxIters)
  let rTol = if f.cfg.thermalTol > T(0): f.cfg.thermalTol else: (when T is float32: T(1e-6) else: T(1e-12))

  var ctx = ThermPcgCtx[T](
    n: nf, dt: subDt,
    invRho0Ref: T(1) / f.cfg.restDensity,
    h2: f.kernel.h2, invH: f.kernel.invH, cGradW: f.kernel.cGradW,
    eps2: T(0.01) * f.kernel.h2,
    isMultiphase: f.isMultiphase, useSlab: useSlab,
    ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
    hasStaticTherm: hasStaticTherm,
    sbHasOv: useSlab and hasStaticTherm and f.scratch.sbSlab.hasOverflow,
    hasSbTemp: hasSbTemp,
    hasSbCondPer: hasSbCondPer,
    hasSbRobin: hasSbRobin,
    hasSbFlux: hasSbFlux,
    hasSbNorm: hasSbNorm,
    ffMax: f.scratch.ffSlab.maxSlab, sbMax: f.scratch.sbSlab.maxSlab,
    kernel: f.kernel,
    mSingle: f.particleMass, rho0Single: f.cfg.restDensity,
    sbCond: f.staticBoundaryConductivity,
    invXiWallFlux: T(1) / xiFlux,
    invXiWallFluxIso: T(1) / xiFluxIso,
    singleTherm: f.cfg.thermal,
    hasSurfBc: hasSurfBc,
    singleSurfBc: f.cfg.thermalSurfaceBc,
    surfDelta: if hasSurfBc: cast[ptr UncheckedArray[T]](addr f.scratch.surfDelta[0]) else: nil,
    px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
    py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
    pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
    rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    pMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    cEff: cast[ptr UncheckedArray[T]](addr f.scratch.thermCeFF[0]),
    tStar: cast[ptr UncheckedArray[T]](addr f.scratch.thermTStar[0]),
    h0: cast[ptr UncheckedArray[T]](addr f.scratch.thermH0[0]),
    hCur: cast[ptr UncheckedArray[T]](addr f.scratch.thermHCur[0]),
    inX: cast[ptr UncheckedArray[T]](addr f.scratch.thermP[0]),
    outX: cast[ptr UncheckedArray[T]](addr f.scratch.thermAp[0]),
    rhs: cast[ptr UncheckedArray[T]](addr f.scratch.thermB[0]),
    diag: cast[ptr UncheckedArray[T]](addr f.scratch.thermDiag[0]),
    phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if f.isMultiphase and f.phases.len > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    ffCnt: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]) else: nil,
    ffSlab: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]) else: nil,
    ffOvOff: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]) else: nil,
    ffOvIdx: if useSlab and f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    ffOff: if not useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
    ffIdx: if not useSlab and f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
    sbx: if hasStaticTherm: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
    sby: if hasStaticTherm: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
    sbz: if hasStaticTherm: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
    sbPsi: if hasStaticTherm: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
    sbTemp: if hasStaticTherm and hasSbTemp: cast[ptr UncheckedArray[T]](addr f.staticBoundaryTemp[0]) else: nil,
    sbCondPer: if hasStaticTherm and hasSbCondPer: cast[ptr UncheckedArray[T]](addr f.staticBoundaryConductivityPerParticle[0]) else: nil,
    sbRobinH: if hasStaticTherm and hasSbRobin: cast[ptr UncheckedArray[T]](addr f.staticBoundaryRobinH[0]) else: nil,
    sbImposedFlux: if hasStaticTherm and hasSbFlux: cast[ptr UncheckedArray[T]](addr f.staticBoundaryImposedFlux[0]) else: nil,
    sbNorm: if hasStaticTherm and hasSbNorm: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryNormal[0]) else: nil,
    sbCnt: if useSlab and hasStaticTherm: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
    sbSlab: if useSlab and hasStaticTherm: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
    sbOvOff: if useSlab and hasStaticTherm: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
    sbOvIdx: if useSlab and hasStaticTherm and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
    sbOff: if (not useSlab) and hasStaticTherm: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]) else: nil,
    sbIdx: if (not useSlab) and hasStaticTherm and f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
    hasP1: hasP1,
    p1Brute: p1Brute,
    singleBetaPM: f.cfg.participatingMedia,
    hasBoiling: hasBoiling,
    hasCond: hasCond,
    hasVaporOpt: hasVaporOpt,
    singleBoil: f.cfg.boiling,
    singleVP: f.cfg.vaporPlume,
    singleVO: f.cfg.vaporOptical,
    vel: if f.vel.len == nf: cast[ptr UncheckedArray[Vec3[T]]](addr f.vel[0]) else: nil,
    vaporFrac: if f.vaporFrac.len == nf: cast[ptr UncheckedArray[T]](addr f.vaporFrac[0]) else: nil,
    gasFrac: if f.hasActiveNcg() and f.gasFrac.len == nf: cast[ptr UncheckedArray[T]](addr f.gasFrac[0]) else: nil,
    combHeatJ: if (f.hasActiveSoot() or f.hasActiveTwoStepCombustion() or f.hasActiveWallSootOxidation()) and f.combHeatJ.len == nf: cast[ptr UncheckedArray[T]](addr f.combHeatJ[0]) else: nil,
    singleNcg: f.cfg.ncg,
    hasWallSootThermal: f.hasActiveWallSootThermal() and f.sbFoulVol.len == f.staticBoundaryPos.len and f.sbFoulVol.len > 0,
    singleWallSootTh: f.cfg.wallSootThermal,
    sbFoulVol: if f.hasActiveWallSootThermal() and f.sbFoulVol.len == f.staticBoundaryPos.len and f.sbFoulVol.len > 0: cast[ptr UncheckedArray[T]](addr f.sbFoulVol[0]) else: nil,
  )

  var totalIters = 0
  var picUsed = 0
  for pic in 0 ..< maxPicard:
    inc picUsed
    if pool != nil:
      pool[].parallelFor(nf, 32, thermBuildRhsDiagWorker[T], addr ctx)
    else:
      thermBuildRhsDiagWorker[T](0, nf, addr ctx)

    let bNorm = sqrt(thermDetDot(f.scratch.thermB, f.scratch.thermB, nf, f.scratch.pcgChunkSums, pool))
    if bNorm <= T(1e-30):
      break
    let tolAbs = rTol * max(bNorm, T(1e-12))

    for i in 0 ..< nf:
      f.scratch.thermDt[i] = T(0)
      let ri = f.scratch.thermB[i]
      f.scratch.thermR[i] = ri
      let zi = ri / f.scratch.thermDiag[i]
      f.scratch.thermZ[i] = zi
      f.scratch.thermP[i] = zi

    var rz = thermDetDot(f.scratch.thermR, f.scratch.thermZ, nf, f.scratch.pcgChunkSums, pool)
    var it = 0
    while it < maxIters:
      let rNorm = sqrt(thermDetDot(f.scratch.thermR, f.scratch.thermR, nf, f.scratch.pcgChunkSums, pool))
      if rNorm <= tolAbs:
        break
      if pool != nil:
        pool[].parallelFor(nf, 32, thermSpmvWorker[T], addr ctx)
      else:
        thermSpmvWorker[T](0, nf, addr ctx)
      let pap = thermDetDot(f.scratch.thermP, f.scratch.thermAp, nf, f.scratch.pcgChunkSums, pool)
      if pap <= T(1e-30):
        break
      let alpha = rz / pap
      for i in 0 ..< nf:
        f.scratch.thermDt[i] += alpha * f.scratch.thermP[i]
        let ri = f.scratch.thermR[i] - alpha * f.scratch.thermAp[i]
        f.scratch.thermR[i] = ri
        f.scratch.thermZ[i] = ri / f.scratch.thermDiag[i]
      let rzNew = thermDetDot(f.scratch.thermR, f.scratch.thermZ, nf, f.scratch.pcgChunkSums, pool)
      if abs(rz) <= T(1e-30):
        inc it
        break
      let beta = rzNew / rz
      for i in 0 ..< nf:
        f.scratch.thermP[i] = f.scratch.thermZ[i] + beta * f.scratch.thermP[i]
      rz = rzNew
      inc it
    totalIters += it

    var maxRelDt = T(0)
    if hasBoiling:
      for i in 0 ..< nf:
        let dti = f.scratch.thermDt[i]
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
      if maxRelDt <= (when T is float32: T(1e-5) else: T(1e-10)):
        break
    else:
      for i in 0 ..< nf:
        let dti = f.scratch.thermDt[i]
        let tNew = f.scratch.thermTStar[i] + dti
        f.scratch.thermTStar[i] = tNew
        let rel = abs(dti) / max(abs(tNew), T(1))
        if rel > maxRelDt: maxRelDt = rel

      if needsPicard:
        for i in 0 ..< nf:
          let tp = if f.isMultiphase: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
          let hStar = enthalpyFromTemp(tp, f.scratch.thermTStar[i])
          f.scratch.thermHCur[i] = hStar
          f.scratch.thermCeFF[i] = evalEnthalpyState(tp, hStar).dH_dT
        if maxRelDt <= (when T is float32: T(1e-5) else: T(1e-10)):
          break

  # Conservative enthalpy update from converged implicit pairwise & surface fluxes
  if pool != nil:
    pool[].parallelFor(nf, 32, thermConservFluxWorker[T], addr ctx)
  else:
    thermConservFluxWorker[T](0, nf, addr ctx)

  # Commit converged thermal state
  f.lastThermalPicardIters = picUsed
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
  totalIters

type
  GranularCtx[T: SomeFloat] = object
    dGrain, muStatic, muKinetic, omega, invMassSingle: T
    isMultiphase, useSlab, ffHasOv, hasStatic, sbHasOv: bool
    ffMax, sbMax: int32
    pos0: ptr UncheckedArray[Vec3[T]]
    predVec: ptr UncheckedArray[Vec3[T]]
    dpVec: ptr UncheckedArray[Vec3[T]]
    px, py, pz: ptr UncheckedArray[T]
    dpx, dpy, dpz: ptr UncheckedArray[T]
    pInvMass: ptr UncheckedArray[T]
    sbx, sby, sbz: ptr UncheckedArray[T]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    sbOff, sbIdx: ptr UncheckedArray[int32]

proc granularJacobiWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr GranularCtx[T]](rawCtx)
  let dGrain = ctx.dGrain
  let muS = ctx.muStatic
  let muK = ctx.muKinetic
  let omega = ctx.omega
  for i in startIdx ..< endIdx:
    let xi = if ctx.useSlab: ctx.px[i] else: ctx.predVec[i].x
    let yi = if ctx.useSlab: ctx.py[i] else: ctx.predVec[i].y
    let zi = if ctx.useSlab: ctx.pz[i] else: ctx.predVec[i].z
    let p0i = ctx.pos0[i]
    let dxi0 = xi - p0i.x; let dyi0 = yi - p0i.y; let dzi0 = zi - p0i.z
    let wI = if ctx.isMultiphase: ctx.pInvMass[i] else: ctx.invMassSingle
    var ax = T(0); var ay = T(0); var az = T(0)

    template accFluid(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let xj = if ctx.useSlab: ctx.px[j] else: ctx.predVec[j].x
        let yj = if ctx.useSlab: ctx.py[j] else: ctx.predVec[j].y
        let zj = if ctx.useSlab: ctx.pz[j] else: ctx.predVec[j].z
        let p0j = ctx.pos0[j]
        let wJ = if ctx.isMultiphase: ctx.pInvMass[j] else: ctx.invMassSingle
        let res = evalMacklinGranularPair(
          xi - xj, yi - yj, zi - zj,
          dxi0 - (xj - p0j.x), dyi0 - (yj - p0j.y), dzi0 - (zj - p0j.z),
          dGrain, wI, wJ, muS, muK
        )
        if res.hasContact:
          ax += res.dpIx; ay += res.dpIy; az += res.dpIz

    if ctx.useSlab:
      let cnt = int(ctx.ffCnt[i])
      let base = i * int(ctx.ffMax)
      let lim = min(cnt, int(ctx.ffMax))
      for k in 0 ..< lim: accFluid(ctx.ffSlab[base + k])
      if ctx.ffHasOv and cnt > int(ctx.ffMax):
        for e in int(ctx.ffOvOff[i]) ..< int(ctx.ffOvOff[i + 1]): accFluid(ctx.ffOvIdx[e])
    else:
      for e in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]): accFluid(ctx.ffIdx[e])

    if ctx.hasStatic:
      template accWall(bIdx: int32) =
        let b = int(bIdx)
        let res = evalMacklinGranularPair(
          xi - ctx.sbx[b], yi - ctx.sby[b], zi - ctx.sbz[b],
          dxi0, dyi0, dzi0,
          dGrain, wI, T(0), muS, muK
        )
        if res.hasContact:
          ax += res.dpIx; ay += res.dpIy; az += res.dpIz
      if ctx.useSlab:
        let scnt = int(ctx.sbCnt[i])
        let sbase = i * int(ctx.sbMax)
        let slim = min(scnt, int(ctx.sbMax))
        for k in 0 ..< slim: accWall(ctx.sbSlab[sbase + k])
        if ctx.sbHasOv and scnt > int(ctx.sbMax):
          for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): accWall(ctx.sbOvIdx[e])
      else:
        for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): accWall(ctx.sbIdx[e])

    if ctx.useSlab:
      ctx.dpx[i] = ax * omega; ctx.dpy[i] = ay * omega; ctx.dpz[i] = az * omega
    else:
      ctx.dpVec[i] = vec3(ax * omega, ay * omega, az * omega)

proc applyMacklinGranularFriction*[T: SomeFloat](
  f: var PbfFluidSystem[T]; useSlab: bool; poolPtr: ptr ForkJoinPool
) =
  ## Position-based Macklin et al. (2014) Jacobi hard-sphere granular contact +
  ## static/kinetic Coulomb friction. Must be invoked AFTER PBF density iterations
  ## and BEFORE committing `vel = (pred - pos) * invSubDt; pos = pred`.
  if not f.cfg.granular.enabled: return
  let nf = f.pos.len
  if nf == 0: return
  let dGrain = if f.cfg.granular.grainDiameter > T(0): f.cfg.granular.grainDiameter else: f.cfg.particleSpacing
  let nIters = max(1, f.cfg.granular.iterations)
  let omega = if f.cfg.granular.omega > T(0): f.cfg.granular.omega else: T(0.5)
  let hasStatic = f.staticBoundaryPos.len > 0
  var ctx = GranularCtx[T](
    dGrain: dGrain,
    muStatic: max(T(0), f.cfg.granular.muStatic),
    muKinetic: max(T(0), min(f.cfg.granular.muKinetic, f.cfg.granular.muStatic)),
    omega: omega,
    invMassSingle: f.invParticleMass,
    isMultiphase: f.isMultiphase,
    useSlab: useSlab,
    ffHasOv: useSlab and f.scratch.ffSlab.hasOverflow,
    hasStatic: hasStatic,
    sbHasOv: useSlab and hasStatic and f.scratch.sbSlab.hasOverflow,
    ffMax: f.scratch.ffSlab.maxSlab,
    sbMax: f.scratch.sbSlab.maxSlab,
    pos0: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    predVec: if not useSlab: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.pred[0]) else: nil,
    dpVec: if not useSlab: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.dp[0]) else: nil,
    px: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]) else: nil,
    py: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]) else: nil,
    pz: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]) else: nil,
    dpx: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.dpX[0]) else: nil,
    dpy: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.dpY[0]) else: nil,
    dpz: if useSlab: cast[ptr UncheckedArray[T]](addr f.scratch.dpZ[0]) else: nil,
    pInvMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pInvMass[0]) else: nil,
    sbx: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
    sby: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
    sbz: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
    ffCnt: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]) else: nil,
    ffSlab: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]) else: nil,
    ffOvOff: if useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]) else: nil,
    ffOvIdx: if useSlab and f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    ffOff: if not useSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
    ffIdx: if not useSlab and f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
    sbCnt: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
    sbSlab: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
    sbOvOff: if useSlab and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
    sbOvIdx: if useSlab and hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
    sbOff: if (not useSlab) and hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]) else: nil,
    sbIdx: if (not useSlab) and hasStatic and f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
  )
  for _ in 0 ..< nIters:
    if poolPtr != nil:
      poolPtr[].parallelFor(nf, 64, granularJacobiWorker[T], addr ctx)
    else:
      granularJacobiWorker[T](0, nf, addr ctx)
    if useSlab:
      for i in 0 ..< nf:
        f.scratch.predX[i] += f.scratch.dpX[i]
        f.scratch.predY[i] += f.scratch.dpY[i]
        f.scratch.predZ[i] += f.scratch.dpZ[i]
    else:
      for i in 0 ..< nf:
        f.scratch.pred[i] = f.scratch.pred[i] + f.scratch.dp[i]

# ==============================================================================
# Slice 31: Multi-Species NCG (Henry partition + M-matrix SPD species diffusion PCG)
# & Pressure-Driven Cavitation (RP / Keller-Miksis bubbles + logistic Schnerr-Sauer)
# ==============================================================================

proc hasActiveNcg*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Slice 31: true when multi-species non-condensable gas transport is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].ncg.enabled:
        return true
    return false
  f.cfg.ncg.enabled

proc hasActiveCavitation*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Slice 31: true when pressure-driven cavitation (bubble dynamics / Schnerr-Sauer) is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].cavitation.enabled:
        return true
    return false
  f.cfg.cavitation.enabled

func ncgDefOf[T: SomeFloat](f: PbfFluidSystem[T]; i: int): NcgMixtureDef[T] {.inline.} =
  if f.isMultiphase and f.phases.len > 0 and f.phaseId.len == f.pos.len:
    f.phases[int(f.phaseId[i])].ncg
  else:
    f.cfg.ncg

func cavDefOf[T: SomeFloat](f: PbfFluidSystem[T]; i: int): CavitationDef[T] {.inline.} =
  if f.isMultiphase and f.phases.len > 0 and f.phaseId.len == f.pos.len:
    f.phases[int(f.phaseId[i])].cavitation
  else:
    f.cfg.cavitation

proc ensureSlice31NcgState[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let n = f.pos.len
  if f.gasFrac.len != n:
    let old = f.gasFrac.len
    f.gasFrac.setLen(n)
    for i in old ..< n: f.gasFrac[i] = T(0)

proc ensureSlice31CavState[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let n = f.pos.len
  if f.bubbleR.len != n:
    let old = f.bubbleR.len
    f.bubbleR.setLen(n); f.bubbleRDot.setLen(n); f.bubbleR0.setLen(n)
    f.bubblePGas0.setLen(n); f.cavAcImpulse.setLen(n); f.cavEAvail.setLen(n)
    f.cavAcImpulseSigned.setLen(n); f.cavEAcoustic.setLen(n)
    f.cavSPeak.setLen(n); f.cavTPeakRel.setLen(n)
    let rNuc = T(1e-5)
    for i in old ..< n:
      f.bubbleR[i] = rNuc; f.bubbleRDot[i] = T(0); f.bubbleR0[i] = rNuc
      f.bubblePGas0[i] = T(0); f.cavAcImpulse[i] = T(0); f.cavEAvail[i] = T(0)
      f.cavAcImpulseSigned[i] = T(0); f.cavEAcoustic[i] = T(0)
      f.cavSPeak[i] = T(0); f.cavTPeakRel[i] = T(0)
  if f.vaporFrac.len != n:
    let old = f.vaporFrac.len
    f.vaporFrac.setLen(n)
    for i in old ..< n: f.vaporFrac[i] = T(0)

proc setParticleGasFrac*[T: SomeFloat](f: var PbfFluidSystem[T]; idx: int; fg: T) =
  ## Slice 31: sets particle `idx` total non-condensable gas mass fraction (allocates lazily).
  let n = f.pos.len
  if idx < 0 or idx >= n: return
  if f.gasFrac.len != n:
    let old = f.gasFrac.len
    f.gasFrac.setLen(n)
    for i in old ..< n: f.gasFrac[i] = T(0)
  f.gasFrac[idx] = clamp(fg, T(0), T(1))

proc setParticleBubbleState*[T: SomeFloat](
  f: var PbfFluidSystem[T]; idx: int; r, rDot, r0, pGas0: T
) =
  ## Slice 31: sets particle `idx` cavitation bubble state (allocates lazily).
  let n = f.pos.len
  if idx < 0 or idx >= n: return
  f.ensureSlice31CavState()
  f.bubbleR[idx] = max(r, T(1e-9))
  f.bubbleRDot[idx] = rDot
  f.bubbleR0[idx] = max(r0, T(1e-9))
  f.bubblePGas0[idx] = max(pGas0, T(0))

type
  SpeciesWorkerCtx[T: SomeFloat] = object
    nf: int
    dt, diffD, h2, eps2, mSingle, rho0Single, h: T
    isMultiphase, useSlab, ffHasOv: bool
    px, py, pz, rho, fg, inX, outY, diag, rhs, pMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    ffCnt, ffSlab, ffOvOff, ffOvIdx, ffOff, ffIdx: ptr UncheckedArray[int32]
    ffMax: int32

func speciesWendlandGradOverR[T: SomeFloat](r2, h: T): T {.inline.} =
  let r = sqrt(r2)
  let q = r / h
  if q >= T(1) or r <= T(1e-12): return T(0)
  let omq = T(1) - q
  let sigma = T(21.0 / (2.0 * PI)) / (h * h * h)
  -T(20) * sigma * omq * omq * omq / (h * h)

proc speciesDiagRhsWorker[T: SomeFloat](startIdx, endIdx: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SpeciesWorkerCtx[T]](user)
  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let mi = if c.isMultiphase: c.pMass[i] else: c.mSingle
    let rho0i = if c.isMultiphase: c.phases[int(c.phaseId[i])].restDensity else: c.rho0Single
    let vi = mi / max(c.rho[i], T(0.25) * rho0i)
    var dAcc = mi
    template acc(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let dx = xi - c.px[j]; let dy = yi - c.py[j]; let dz = zi - c.pz[j]
        let r2 = dx*dx + dy*dy + dz*dz
        if r2 < c.h2 and r2 > T(1e-24):
          let mj = if c.isMultiphase: c.pMass[j] else: c.mSingle
          let rho0j = if c.isMultiphase: c.phases[int(c.phaseId[j])].restDensity else: c.rho0Single
          let vj = mj / max(c.rho[j], T(0.25) * rho0j)
          let gij = c.rho0Single * vi * vj * c.diffD * (-speciesWendlandGradOverR(r2, c.h)) * r2 / (r2 + c.eps2)
          dAcc += c.dt * gij
    if c.useSlab:
      let cnt = int(c.ffCnt[i])
      let base = i * int(c.ffMax)
      let lim = min(cnt, int(c.ffMax))
      for k in 0 ..< lim: acc(c.ffSlab[base + k])
      if c.ffHasOv and cnt > int(c.ffMax):
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): acc(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): acc(c.ffIdx[e])
    c.diag[i] = dAcc
    c.rhs[i] = mi * c.fg[i]

proc speciesMatvecWorker[T: SomeFloat](startIdx, endIdx: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SpeciesWorkerCtx[T]](user)
  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let mi = if c.isMultiphase: c.pMass[i] else: c.mSingle
    let rho0i = if c.isMultiphase: c.phases[int(c.phaseId[i])].restDensity else: c.rho0Single
    let vi = mi / max(c.rho[i], T(0.25) * rho0i)
    let ui = c.inX[i]
    var ax = mi * ui
    template acc(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let dx = xi - c.px[j]; let dy = yi - c.py[j]; let dz = zi - c.pz[j]
        let r2 = dx*dx + dy*dy + dz*dz
        if r2 < c.h2 and r2 > T(1e-24):
          let mj = if c.isMultiphase: c.pMass[j] else: c.mSingle
          let rho0j = if c.isMultiphase: c.phases[int(c.phaseId[j])].restDensity else: c.rho0Single
          let vj = mj / max(c.rho[j], T(0.25) * rho0j)
          let gij = c.rho0Single * vi * vj * c.diffD * (-speciesWendlandGradOverR(r2, c.h)) * r2 / (r2 + c.eps2)
          ax += c.dt * gij * (ui - c.inX[j])
    if c.useSlab:
      let cnt = int(c.ffCnt[i])
      let base = i * int(c.ffMax)
      let lim = min(cnt, int(c.ffMax))
      for k in 0 ..< lim: acc(c.ffSlab[base + k])
      if c.ffHasOv and cnt > int(c.ffMax):
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): acc(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): acc(c.ffIdx[e])
    c.outY[i] = ax

proc applySpeciesDiffusionImplicitPcg*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  dt: T;
  useSlab: bool;
  poolPtr: ptr ForkJoinPool = nil;
): int =
  ## Slice 31: conservative implicit M-matrix SPD PCG diffusion of the non-condensable gas
  ## mass fraction `gasFrac` over the live fluid-fluid neighbor lists (slab or CSR), followed by
  ## the Sander (2023) Henry's-law dissolved/free equilibrium split at the suction-clamped local
  ## pressure reconstructed from `f.scratch.lam` (Trap 2). Zero steady-state allocations.
  let nf = f.pos.len
  if nf == 0 or dt <= T(0) or not f.hasActiveNcg():
    return 0
  f.ensureSlice31NcgState()
  var diffD = f.cfg.ncg.speciesDiffusivity
  if f.isMultiphase and f.phases.len > 0:
    diffD = T(0)
    for p in 0 ..< f.phases.len:
      if f.phases[p].ncg.enabled:
        diffD = max(diffD, f.phases[p].ncg.speciesDiffusivity)
  let slabOk = useSlab and f.scratch.ffSlab.active and f.scratch.ffSlab.counts.len >= nf
  let csrOk = (not slabOk) and f.scratch.ffOff.len == nf + 1
  if diffD > T(0) and (slabOk or csrOk) and f.scratch.rho.len >= nf:
    if f.scratch.specB.len != nf:
      f.scratch.specB.setLen(nf); f.scratch.specDiag.setLen(nf); f.scratch.specX.setLen(nf)
      f.scratch.specR.setLen(nf); f.scratch.specZ.setLen(nf); f.scratch.specP.setLen(nf)
      f.scratch.specAp.setLen(nf)
    let usePred = f.scratch.predX.len >= nf and f.scratch.predY.len >= nf and f.scratch.predZ.len >= nf
    var ctx = SpeciesWorkerCtx[T](
      nf: nf, dt: dt, diffD: diffD,
      h: f.kernel.h, h2: f.kernel.h * f.kernel.h,
      eps2: T(0.01) * f.kernel.h * f.kernel.h,
      mSingle: f.particleMass, rho0Single: f.cfg.restDensity,
      isMultiphase: f.isMultiphase and f.pMass.len == nf and f.phaseId.len == nf and f.phases.len > 0,
      useSlab: slabOk,
      rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
      fg: cast[ptr UncheckedArray[T]](addr f.gasFrac[0]),
      inX: cast[ptr UncheckedArray[T]](addr f.scratch.specX[0]),
      outY: cast[ptr UncheckedArray[T]](addr f.scratch.specAp[0]),
      diag: cast[ptr UncheckedArray[T]](addr f.scratch.specDiag[0]),
      rhs: cast[ptr UncheckedArray[T]](addr f.scratch.specB[0]),
      pMass: if f.isMultiphase and f.pMass.len == nf: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
      phaseId: if f.isMultiphase and f.phaseId.len == nf: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
      phases: if f.isMultiphase and f.phases.len > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    )
    if usePred:
      ctx.px = cast[ptr UncheckedArray[T]](addr f.scratch.predX[0])
      ctx.py = cast[ptr UncheckedArray[T]](addr f.scratch.predY[0])
      ctx.pz = cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0])
    else:
      # fall back to committed positions packed into SoA scratch is not possible without allocs;
      # predX is always sized to nf by reserveScratch, so this branch is unreachable in practice.
      ctx.px = cast[ptr UncheckedArray[T]](addr f.scratch.predX[0])
      ctx.py = cast[ptr UncheckedArray[T]](addr f.scratch.predY[0])
      ctx.pz = cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0])
    if slabOk:
      ctx.ffHasOv = f.scratch.ffSlab.hasOverflow
      ctx.ffMax = f.scratch.ffSlab.maxSlab
      ctx.ffCnt = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0])
      ctx.ffSlab = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0])
      ctx.ffOvOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0])
      ctx.ffOvIdx = if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil
    else:
      ctx.ffOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0])
      ctx.ffIdx = if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil

    if poolPtr != nil:
      poolPtr[].parallelFor(nf, 64, speciesDiagRhsWorker[T], addr ctx)
    else:
      speciesDiagRhsWorker[T](0, nf, addr ctx)

    for i in 0 ..< nf: f.scratch.specX[i] = f.gasFrac[i]
    if poolPtr != nil:
      poolPtr[].parallelFor(nf, 64, speciesMatvecWorker[T], addr ctx)
    else:
      speciesMatvecWorker[T](0, nf, addr ctx)

    var rz = T(0)
    var bNorm2 = T(0)
    for i in 0 ..< nf:
      f.scratch.specR[i] = f.scratch.specB[i] - f.scratch.specAp[i]
      f.scratch.specZ[i] = f.scratch.specR[i] / max(f.scratch.specDiag[i], T(1e-30))
      f.scratch.specP[i] = f.scratch.specZ[i]
      rz += f.scratch.specR[i] * f.scratch.specZ[i]
      bNorm2 += f.scratch.specB[i] * f.scratch.specB[i]
    let tol = when T is float32: T(1e-6) else: T(1e-13)
    let tol2 = tol * tol * max(bNorm2, T(1e-30))
    var iters = 0
    for it in 1 .. 60:
      if rz <= tol2: break
      iters = it
      ctx.inX = cast[ptr UncheckedArray[T]](addr f.scratch.specP[0])
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, speciesMatvecWorker[T], addr ctx)
      else:
        speciesMatvecWorker[T](0, nf, addr ctx)
      var pAp = T(0)
      for i in 0 ..< nf: pAp += f.scratch.specP[i] * f.scratch.specAp[i]
      if pAp <= T(1e-30): break
      let alpha = rz / pAp
      var rzNew = T(0)
      for i in 0 ..< nf:
        f.scratch.specX[i] += alpha * f.scratch.specP[i]
        f.scratch.specR[i] -= alpha * f.scratch.specAp[i]
        f.scratch.specZ[i] = f.scratch.specR[i] / max(f.scratch.specDiag[i], T(1e-30))
        rzNew += f.scratch.specR[i] * f.scratch.specZ[i]
      if rzNew <= tol2:
        result = iters
        break
      let beta = rzNew / max(rz, T(1e-30))
      for i in 0 ..< nf: f.scratch.specP[i] = f.scratch.specZ[i] + beta * f.scratch.specP[i]
      rz = rzNew
    if result == 0: result = iters
    for i in 0 ..< nf: f.gasFrac[i] = clamp(f.scratch.specX[i], T(0), T(1))

proc applyCavitationSubstep*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  subDt: T;
  uFrame: Vec3[T] = zeroVec3[T]();
  poolPtr: ptr ForkJoinPool = nil;
) =
  ## Slice 31: per-substep pressure-driven cavitation. Reconstructs the suction-clamped local
  ## pressure from `f.scratch.lam` (Trap 2), advances each particle's Rayleigh-Plesset /
  ## Keller-Miksis bubble with adaptive float64 RK4 (accumulating the telescoping acoustic
  ## collapse impulse `cavAcImpulse` and available collapse work `cavEAvail`), and applies the
  ## exact 4-substep logistic Schnerr-Sauer vapor mass transfer to `vaporFrac` (with enthalpy
  ## synchronization when 3-phase boiling is active, Trap 5). Zero steady-state allocations.
  let nf = f.pos.len
  if nf == 0 or subDt <= T(0) or not f.hasActiveCavitation():
    return
  f.ensureSlice31CavState()
  let useBj = f.hasActiveBjerknes()
  if useBj:
    f.ensureSlice35BjerknesState()
  let hasBjDp = useBj and f.scratch.bjDpRadBuf.len == nf
  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  let hasLam = f.scratch.lam.len >= nf
  let syncEnthalpy = f.hasActiveThermal() and f.hasActiveBoiling() and
    f.enthalpy.len == nf and f.temp.len == nf
  let invSubDt64 = 1.0 / max(float64(subDt), 1e-30)
  for i in 0 ..< nf:
    let cav = f.cavDefOf(i)
    if not cav.enabled:
      f.cavAcImpulse[i] = T(0)
      f.cavEAvail[i] = T(0)
      f.cavAcImpulseSigned[i] = T(0)
      f.cavEAcoustic[i] = T(0)
      f.cavSPeak[i] = T(0)
      f.cavTPeakRel[i] = T(0)
      if useBj:
        f.cavVdotMean[i] = T(0)
        f.cavSMeanPrev[i] = T(0)
      continue
    let lamI = if hasLam: f.scratch.lam[i] else: T(0)
    var pLoc = evalLocalFluidPressure(cav, lamI, vol0, subDt, f.vel[i], uFrame)
    if hasBjDp:
      pLoc = max(pLoc + f.scratch.bjDpRadBuf[i], cav.pMin)
    let ncg = f.ncgDefOf(i)
    let tLoc = if f.temp.len == nf: f.temp[i] else: T(293.15)
    let pV = if ncg.enabled: evalPSat(ncg, tLoc) else: T(2338.0)
    # Bubble dynamics
    let st = BubbleState[T](r: f.bubbleR[i], rDot: f.bubbleRDot[i], r0: f.bubbleR0[i], pGas0: f.bubblePGas0[i])
    let res = stepBubbleAdaptiveRk4(cav, st, pLoc, pV, subDt)
    f.bubbleR[i] = res.state.r
    f.bubbleRDot[i] = res.state.rDot
    f.cavAcImpulse[i] = res.acImpulse
    f.cavEAvail[i] = res.eAvail
    f.cavAcImpulseSigned[i] = res.acImpulseSigned
    f.cavEAcoustic[i] = res.eAcousticCapped
    f.cavSPeak[i] = res.sPeakPos
    f.cavTPeakRel[i] = res.tPeakRel
    if useBj:
      let rStart = float64(st.r)
      let rEnd = float64(res.state.r)
      f.cavVdotMean[i] = T(((4.0 * PI) / 3.0) * (rEnd * rEnd * rEnd - rStart * rStart * rStart) * invSubDt64)
      f.cavSMeanPrev[i] = T(float64(res.acImpulseSigned) * invSubDt64)
    # Logistic Schnerr-Sauer mass transfer
    let fvOld = f.vaporFrac[i]
    let (fvNew, _) = stepSchnerrSauerLogistic(cav, fvOld, pLoc, pV, cav.alphaNucMin, subDt)
    if fvNew != fvOld:
      f.vaporFrac[i] = fvNew
      if syncEnthalpy:
        let tp = if f.isMultiphase and f.phases.len > 0: f.phases[int(f.phaseId[i])].thermal else: f.cfg.thermal
        if hasBoilingPhase(tp):
          f.enthalpy[i] = f.enthalpy[i] + tp.latentHeatVap * (fvNew - fvOld)
  discard poolPtr


# ==============================================================================
# Slice 32: Luminous Soot Kinetics + Implicit SPD Diffusion & Particle-Cloud State
# ==============================================================================

proc hasActiveSoot*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Slice 32: true when soot optics/kinetics/combustion is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].sootOptical.enabled:
        return true
    return false
  f.cfg.sootOptical.enabled

proc hasActiveParticleCloud*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Slice 32: true when Rayleigh-Mie-Geometric particle-cloud optics is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].particleCloud.enabled:
        return true
    return false
  f.cfg.particleCloud.enabled

func sootDefOf*[T: SomeFloat](f: PbfFluidSystem[T]; i: int): SootOpticalDef[T] {.inline.} =
  if f.isMultiphase and f.phases.len > 0 and f.phaseId.len == f.pos.len:
    f.phases[int(f.phaseId[i])].sootOptical
  else:
    f.cfg.sootOptical

func partCloudDefOf*[T: SomeFloat](f: PbfFluidSystem[T]; i: int): ParticleCloudOpticalDef[T] {.inline.} =
  if f.isMultiphase and f.phases.len > 0 and f.phaseId.len == f.pos.len:
    f.phases[int(f.phaseId[i])].particleCloud
  else:
    f.cfg.particleCloud

proc ensureSlice32SootState*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let n = f.pos.len
  if f.sootFv.len != n:
    let old = f.sootFv.len
    f.sootFv.setLen(n)
    for i in old ..< n: f.sootFv[i] = T(0)
  if f.fuelFrac.len != n:
    let old = f.fuelFrac.len
    f.fuelFrac.setLen(n)
    for i in old ..< n: f.fuelFrac[i] = T(0)
  if f.oxFrac.len != n:
    let old = f.oxFrac.len
    f.oxFrac.setLen(n)
    for i in old ..< n: f.oxFrac[i] = T(0)
  if f.combHeatJ.len != n:
    let old = f.combHeatJ.len
    f.combHeatJ.setLen(n)
    for i in old ..< n: f.combHeatJ[i] = T(0)

proc ensureSlice32PartCloudState*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let n = f.pos.len
  if f.partFv.len != n:
    let old = f.partFv.len
    f.partFv.setLen(n)
    for i in old ..< n: f.partFv[i] = T(0)

proc setParticleSootState*[T: SomeFloat](
  f: var PbfFluidSystem[T]; idx: int; fv, yFuel, yOx: T
) =
  ## Slice 32: sets particle `idx` soot volume fraction and fuel/oxidizer mass fractions (allocates lazily).
  let n = f.pos.len
  if idx < 0 or idx >= n: return
  f.ensureSlice32SootState()
  let so = f.sootDefOf(idx)
  f.sootFv[idx] = clamp(fv, T(0), max(T(1e-12), so.fvMax))
  f.fuelFrac[idx] = clamp(yFuel, T(0), T(1))
  f.oxFrac[idx] = clamp(yOx, T(0), T(1))

proc setParticleCloudFv*[T: SomeFloat](f: var PbfFluidSystem[T]; idx: int; fv: T) =
  ## Slice 32: sets particle `idx` particle-cloud volume fraction (allocates lazily).
  let n = f.pos.len
  if idx < 0 or idx >= n: return
  f.ensureSlice32PartCloudState()
  f.partFv[idx] = max(T(0), fv)

type
  SootKineticsCtx[T: SomeFloat] = object
    nf: int
    dt, mSingle: T
    isMultiphase: bool
    hasTemp: bool
    singleSoot: SootOpticalDef[T]
    singleTref: T
    pMass, temp, sootFv, fuelFrac, oxFrac, combHeatJ: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]

proc sootKineticsWorker[T: SomeFloat](startIdx, endIdx: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SootKineticsCtx[T]](user)
  for i in startIdx ..< endIdx:
    let so = if c.isMultiphase: c.phases[int(c.phaseId[i])].sootOptical else: c.singleSoot
    if not so.enabled:
      c.combHeatJ[i] = T(0)
      continue
    let mi = if c.isMultiphase: c.pMass[i] else: c.mSingle
    let tk =
      if c.hasTemp: c.temp[i]
      elif c.isMultiphase: c.phases[int(c.phaseId[i])].thermal.tRef
      else: c.singleTref
    let st = stepSootAndCombustionKinetics(
      so, c.sootFv[i], c.fuelFrac[i], c.oxFrac[i], tk, mi, c.dt
    )
    c.sootFv[i] = st.fvNew
    c.fuelFrac[i] = st.yFuelNew
    c.oxFrac[i] = st.yOxNew
    c.combHeatJ[i] = st.qCombJ

proc applySootKineticsAndDiffusionSubstep*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  dt: T;
  useSlab: bool;
  poolPtr: ptr ForkJoinPool = nil;
): int =
  ## Slice 32: conservative implicit SPD PCG diffusion of soot volume fraction `sootFv`
  ## (when diffusivity > 0 and neighbor lists are populated) followed by unconditionally bounded
  ## exponential-Euler soot formation/oxidation and 1-step exothermic combustion heat release
  ## stored into `f.combHeatJ[i]` [J] for SPD-safe thermal dual-commit. Zero steady-state allocs.
  let nf = f.pos.len
  if nf == 0 or dt <= T(0) or not f.hasActiveSoot():
    return 0
  f.ensureSlice32SootState()
  var diffD = f.cfg.sootOptical.diffusivity
  if f.isMultiphase and f.phases.len > 0:
    diffD = T(0)
    for p in 0 ..< f.phases.len:
      if f.phases[p].sootOptical.enabled:
        diffD = max(diffD, f.phases[p].sootOptical.diffusivity)
  let slabOk = useSlab and f.scratch.ffSlab.active and f.scratch.ffSlab.counts.len >= nf
  let csrOk = (not slabOk) and f.scratch.ffOff.len == nf + 1
  if diffD > T(0) and (slabOk or csrOk) and f.scratch.rho.len >= nf and
     f.scratch.predX.len >= nf and f.scratch.predY.len >= nf and f.scratch.predZ.len >= nf:
    if f.scratch.specB.len != nf:
      f.scratch.specB.setLen(nf); f.scratch.specDiag.setLen(nf); f.scratch.specX.setLen(nf)
      f.scratch.specR.setLen(nf); f.scratch.specZ.setLen(nf); f.scratch.specP.setLen(nf)
      f.scratch.specAp.setLen(nf)
    var ctx = SpeciesWorkerCtx[T](
      nf: nf, dt: dt, diffD: diffD,
      h: f.kernel.h, h2: f.kernel.h * f.kernel.h,
      eps2: T(0.01) * f.kernel.h * f.kernel.h,
      mSingle: f.particleMass, rho0Single: f.cfg.restDensity,
      isMultiphase: f.isMultiphase and f.pMass.len == nf and f.phaseId.len == nf and f.phases.len > 0,
      useSlab: slabOk,
      px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
      py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
      pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
      rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
      fg: cast[ptr UncheckedArray[T]](addr f.sootFv[0]),
      inX: cast[ptr UncheckedArray[T]](addr f.scratch.specX[0]),
      outY: cast[ptr UncheckedArray[T]](addr f.scratch.specAp[0]),
      diag: cast[ptr UncheckedArray[T]](addr f.scratch.specDiag[0]),
      rhs: cast[ptr UncheckedArray[T]](addr f.scratch.specB[0]),
      pMass: if f.isMultiphase and f.pMass.len == nf: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
      phaseId: if f.isMultiphase and f.phaseId.len == nf: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
      phases: if f.isMultiphase and f.phases.len > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    )
    if slabOk:
      ctx.ffHasOv = f.scratch.ffSlab.hasOverflow
      ctx.ffMax = f.scratch.ffSlab.maxSlab
      ctx.ffCnt = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0])
      ctx.ffSlab = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0])
      ctx.ffOvOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0])
      ctx.ffOvIdx = if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil
    else:
      ctx.ffOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0])
      ctx.ffIdx = if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil

    if poolPtr != nil:
      poolPtr[].parallelFor(nf, 64, speciesDiagRhsWorker[T], addr ctx)
    else:
      speciesDiagRhsWorker[T](0, nf, addr ctx)

    for i in 0 ..< nf: f.scratch.specX[i] = f.sootFv[i]
    if poolPtr != nil:
      poolPtr[].parallelFor(nf, 64, speciesMatvecWorker[T], addr ctx)
    else:
      speciesMatvecWorker[T](0, nf, addr ctx)

    var rz = T(0)
    var bNorm2 = T(0)
    for i in 0 ..< nf:
      f.scratch.specR[i] = f.scratch.specB[i] - f.scratch.specAp[i]
      f.scratch.specZ[i] = f.scratch.specR[i] / max(f.scratch.specDiag[i], T(1e-30))
      f.scratch.specP[i] = f.scratch.specZ[i]
      rz += f.scratch.specR[i] * f.scratch.specZ[i]
      bNorm2 += f.scratch.specB[i] * f.scratch.specB[i]
    let tol = when T is float32: T(1e-6) else: T(1e-13)
    let tol2 = tol * tol * max(bNorm2, T(1e-30))
    var iters = 0
    for it in 1 .. 60:
      if rz <= tol2: break
      iters = it
      ctx.inX = cast[ptr UncheckedArray[T]](addr f.scratch.specP[0])
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, speciesMatvecWorker[T], addr ctx)
      else:
        speciesMatvecWorker[T](0, nf, addr ctx)
      var pAp = T(0)
      for i in 0 ..< nf: pAp += f.scratch.specP[i] * f.scratch.specAp[i]
      if pAp <= T(1e-30): break
      let alpha = rz / pAp
      var rzNew = T(0)
      for i in 0 ..< nf:
        f.scratch.specX[i] += alpha * f.scratch.specP[i]
        f.scratch.specR[i] -= alpha * f.scratch.specAp[i]
        f.scratch.specZ[i] = f.scratch.specR[i] / max(f.scratch.specDiag[i], T(1e-30))
        rzNew += f.scratch.specR[i] * f.scratch.specZ[i]
      if rzNew <= tol2:
        result = iters
        break
      let beta = rzNew / max(rz, T(1e-30))
      for i in 0 ..< nf: f.scratch.specP[i] = f.scratch.specZ[i] + beta * f.scratch.specP[i]
      rz = rzNew
    if result == 0: result = iters
    for i in 0 ..< nf:
      let soI = f.sootDefOf(i)
      f.sootFv[i] = clamp(f.scratch.specX[i], T(0), max(T(1e-12), soI.fvMax))

  var kCtx = SootKineticsCtx[T](
    nf: nf, dt: dt, mSingle: f.particleMass,
    isMultiphase: f.isMultiphase and f.pMass.len == nf and f.phaseId.len == nf and f.phases.len > 0,
    hasTemp: f.temp.len == nf,
    singleSoot: f.cfg.sootOptical,
    singleTref: if f.cfg.thermal.tRef > T(0): f.cfg.thermal.tRef else: T(300.0),
    pMass: if f.isMultiphase and f.pMass.len == nf: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    temp: if f.temp.len == nf: cast[ptr UncheckedArray[T]](addr f.temp[0]) else: nil,
    sootFv: cast[ptr UncheckedArray[T]](addr f.sootFv[0]),
    fuelFrac: cast[ptr UncheckedArray[T]](addr f.fuelFrac[0]),
    oxFrac: cast[ptr UncheckedArray[T]](addr f.oxFrac[0]),
    combHeatJ: cast[ptr UncheckedArray[T]](addr f.combHeatJ[0]),
    phaseId: if f.isMultiphase and f.phaseId.len == nf: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if f.isMultiphase and f.phases.len > 0: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
  )
  if poolPtr != nil:
    poolPtr[].parallelFor(nf, 64, sootKineticsWorker[T], addr kCtx)
  else:
    sootKineticsWorker[T](0, nf, addr kCtx)

# ==============================================================================
# Slice 34: Multi-Step Combustion Substep & Deterministic 2-Pass Parallel
#           Talbot (1980) Soot Thermophoresis + Cold-Wall Fouling
# ==============================================================================

proc hasActiveTwoStepCombustion*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Slice 34: true when 2-step hydrocarbon-CO-CO2 combustion kinetics is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].twoStepComb.enabled:
        return true
    return false
  f.cfg.twoStepComb.enabled

proc hasActiveSootThermophoresis*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  ## Slice 34: true when Talbot (1980) soot thermophoresis is enabled.
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].sootThermophoresis.enabled:
        return true
    return false
  f.cfg.sootThermophoresis.enabled

func twoStepCombDefOf*[T: SomeFloat](f: PbfFluidSystem[T]; i: int): TwoStepCombustionDef[T] {.inline.} =
  if f.isMultiphase and f.phases.len > 0 and f.phaseId.len == f.pos.len:
    f.phases[int(f.phaseId[i])].twoStepComb
  else:
    f.cfg.twoStepComb

func sootThermophoresisDefOf*[T: SomeFloat](f: PbfFluidSystem[T]; i: int): SootThermophoresisDef[T] {.inline.} =
  if f.isMultiphase and f.phases.len > 0 and f.phaseId.len == f.pos.len:
    f.phases[int(f.phaseId[i])].sootThermophoresis
  else:
    f.cfg.sootThermophoresis

proc ensureSlice34TwoStepState*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let n = f.pos.len
  if f.fuelFrac.len != n:
    let old = f.fuelFrac.len; f.fuelFrac.setLen(n)
    for i in old ..< n: f.fuelFrac[i] = T(0)
  if f.oxFrac.len != n:
    let old = f.oxFrac.len; f.oxFrac.setLen(n)
    for i in old ..< n: f.oxFrac[i] = T(0)
  if f.coFrac.len != n:
    let old = f.coFrac.len; f.coFrac.setLen(n)
    for i in old ..< n: f.coFrac[i] = T(0)
  if f.co2Frac.len != n:
    let old = f.co2Frac.len; f.co2Frac.setLen(n)
    for i in old ..< n: f.co2Frac[i] = T(0)
  if f.h2oFrac.len != n:
    let old = f.h2oFrac.len; f.h2oFrac.setLen(n)
    for i in old ..< n: f.h2oFrac[i] = T(0)
  if f.combHeatJ.len != n:
    let old = f.combHeatJ.len; f.combHeatJ.setLen(n)
    for i in old ..< n: f.combHeatJ[i] = T(0)

proc setParticleTwoStepSpecies*[T: SomeFloat](
  f: var PbfFluidSystem[T]; idx: int; yFuel, yO2, yCO, yCO2, yH2O: T
) =
  ## Slice 34: sets particle 2-step combustion species mass fractions (allocates lazily).
  let n = f.pos.len
  if idx < 0 or idx >= n: return
  f.ensureSlice34TwoStepState()
  f.fuelFrac[idx] = max(T(0), yFuel)
  f.oxFrac[idx] = max(T(0), yO2)
  f.coFrac[idx] = max(T(0), yCO)
  f.co2Frac[idx] = max(T(0), yCO2)
  f.h2oFrac[idx] = max(T(0), yH2O)

type
  TwoStepCombCtx[T: SomeFloat] = object
    nf: int
    dt, mSingle, singleTref: T
    isMultiphase, hasTemp: bool
    singleDef: TwoStepCombustionDef[T]
    pMass, temp, yFuel, yO2, yCO, yCO2, yH2O, combHeatJ: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]

proc twoStepCombWorker[T: SomeFloat](startIdx, endIdx: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr TwoStepCombCtx[T]](user)
  for i in startIdx ..< endIdx:
    let d = if c.isMultiphase: c.phases[int(c.phaseId[i])].twoStepComb else: c.singleDef
    if not d.enabled:
      continue
    let mi = if c.isMultiphase: c.pMass[i] else: c.mSingle
    let tk =
      if c.hasTemp: c.temp[i]
      elif c.isMultiphase: c.phases[int(c.phaseId[i])].thermal.tRef
      else: c.singleTref
    let r = stepTwoStepCombustionRiccati(
      d, c.yFuel[i], c.yO2[i], c.yCO[i], c.yCO2[i], c.yH2O[i], tk, mi, c.dt
    )
    c.yFuel[i] = r.yFuel
    c.yO2[i] = r.yO2
    c.yCO[i] = r.yCO
    c.yCO2[i] = r.yCO2
    c.yH2O[i] = r.yH2O
    c.combHeatJ[i] = r.qCombJ

proc applyTwoStepCombustionSubstep*[T: SomeFloat](
  f: var PbfFluidSystem[T]; dt: T; poolPtr: ptr ForkJoinPool = nil
) =
  ## Slice 34: Exact Citardauq Riccati 2-step combustion substep (zero steady-state allocs).
  let nf = f.pos.len
  if nf == 0 or dt <= T(0) or not f.hasActiveTwoStepCombustion():
    return
  f.ensureSlice34TwoStepState()
  let isMulti = f.isMultiphase and f.pMass.len == nf and f.phaseId.len == nf and f.phases.len > 0
  var ctx = TwoStepCombCtx[T](
    nf: nf,
    dt: dt,
    mSingle: f.particleMass,
    singleTref: f.cfg.thermal.tRef,
    isMultiphase: isMulti,
    hasTemp: f.temp.len == nf,
    singleDef: f.cfg.twoStepComb,
    pMass: if isMulti: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    temp: if f.temp.len == nf: cast[ptr UncheckedArray[T]](addr f.temp[0]) else: nil,
    yFuel: cast[ptr UncheckedArray[T]](addr f.fuelFrac[0]),
    yO2: cast[ptr UncheckedArray[T]](addr f.oxFrac[0]),
    yCO: cast[ptr UncheckedArray[T]](addr f.coFrac[0]),
    yCO2: cast[ptr UncheckedArray[T]](addr f.co2Frac[0]),
    yH2O: cast[ptr UncheckedArray[T]](addr f.h2oFrac[0]),
    combHeatJ: cast[ptr UncheckedArray[T]](addr f.combHeatJ[0]),
    phaseId: if isMulti: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if isMulti: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
  )
  if poolPtr != nil:
    poolPtr[].parallelFor(nf, 64, twoStepCombWorker[T], addr ctx)
  else:
    twoStepCombWorker[T](0, nf, addr ctx)

type
  SootThermophoresisCtx[T: SomeFloat] = object
    nf, ns: int
    dt64: float64
    h, h2, eps2: T
    mSingle, rho0Single, muSingle: T
    isMultiphase, useSlab, hasPred, hasRho, hasStatic: bool
    singleTh: SootThermophoresisDef[T]
    pos: ptr UncheckedArray[Vec3[T]]
    px, py, pz, rho, temp: ptr UncheckedArray[T]
    fvIn, fvOut, phi: ptr UncheckedArray[T]
    pMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    ffHasOv: bool
    ffMax: int32
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi, sbTemp: ptr UncheckedArray[T]
    sbHasOv: bool
    sbMax: int32
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    sbOff, sbIdx: ptr UncheckedArray[int32]

func thParticleVol[T: SomeFloat](c: ptr SootThermophoresisCtx[T]; i: int): float64 {.inline.} =
  let mi = if c.isMultiphase: float64(c.pMass[i]) else: float64(c.mSingle)
  let rho0 = if c.isMultiphase: float64(c.phases[int(c.phaseId[i])].restDensity) else: float64(c.rho0Single)
  let rhoI = if c.hasRho: max(float64(c.rho[i]), 0.25 * rho0) else: max(rho0, 1e-6)
  mi / rhoI

func thParticleMu[T: SomeFloat](c: ptr SootThermophoresisCtx[T]; i: int): T {.inline.} =
  let raw = if c.isMultiphase: c.phases[int(c.phaseId[i])].rheology.viscosity else: c.muSingle
  if raw > T(0): raw else: T(4e-5)

func thPairRate[T: SomeFloat](c: ptr SootThermophoresisCtx[T]; i, j: int; thI: SootThermophoresisDef[T]): float64 {.inline.} =
  let ti = float64(c.temp[i]); let tj = float64(c.temp[j])
  if ti == tj: return 0.0
  let dx = if c.hasPred: c.px[i] - c.px[j] else: c.pos[i].x - c.pos[j].x
  let dy = if c.hasPred: c.py[i] - c.py[j] else: c.pos[i].y - c.pos[j].y
  let dz = if c.hasPred: c.pz[i] - c.pz[j] else: c.pos[i].z - c.pos[j].z
  let r2 = dx * dx + dy * dy + dz * dz
  if r2 >= c.h2 or r2 <= T(1e-24): return 0.0
  let thJ = if c.isMultiphase: c.phases[int(c.phaseId[j])].sootThermophoresis else: c.singleTh
  let muI = thParticleMu(c, i); let muJ = thParticleMu(c, j)
  let kI = evalSootThermophoreticCoeff(thI, T(ti), muI)
  let kJ = evalSootThermophoreticCoeff(thJ, T(tj), muJ)
  let kIJ = 0.5 * (kI + kJ)
  let rho0I = if c.isMultiphase: float64(c.phases[int(c.phaseId[i])].restDensity) else: float64(c.rho0Single)
  let rho0J = if c.isMultiphase: float64(c.phases[int(c.phaseId[j])].restDensity) else: float64(c.rho0Single)
  let rhoI = if c.hasRho: max(float64(c.rho[i]), 0.25 * rho0I) else: max(rho0I, 1e-6)
  let rhoJ = if c.hasRho: max(float64(c.rho[j]), 0.25 * rho0J) else: max(rho0J, 1e-6)
  let nuIJ = 0.5 * (float64(muI) / rhoI + float64(muJ) / rhoJ)
  let tIJ = (2.0 * ti * tj) / max(ti + tj, 1e-12)
  let vi = thParticleVol(c, i); let vj = thParticleVol(c, j)
  let gIJ = 2.0 * vi * vj * float64(-speciesWendlandGradOverR(r2, c.h)) * (float64(r2) / float64(r2 + c.eps2))
  kIJ * (nuIJ / tIJ) * (ti - tj) * gIJ

func thWallRate[T: SomeFloat](c: ptr SootThermophoresisCtx[T]; i, b: int; thI: SootThermophoresisDef[T]): float64 {.inline.} =
  let ti = float64(c.temp[i]); let tw = float64(c.sbTemp[b])
  if ti <= tw: return 0.0
  let xi = if c.hasPred: c.px[i] else: c.pos[i].x
  let yi = if c.hasPred: c.py[i] else: c.pos[i].y
  let zi = if c.hasPred: c.pz[i] else: c.pos[i].z
  let dx = xi - c.sbPos[b].x; let dy = yi - c.sbPos[b].y; let dz = zi - c.sbPos[b].z
  let r2 = dx * dx + dy * dy + dz * dz
  if r2 >= c.h2 or r2 <= T(1e-24): return 0.0
  let gapMin = max(float64(thI.wallGapMin), 1e-6)
  let rEff2 = max(float64(r2), gapMin * gapMin)
  let vi = thParticleVol(c, i)
  let vw = float64(c.sbPsi[b]) / max(float64(c.rho0Single), 1e-6)
  let muI = thParticleMu(c, i)
  let rho0I = if c.isMultiphase: float64(c.phases[int(c.phaseId[i])].restDensity) else: float64(c.rho0Single)
  let rhoI = if c.hasRho: max(float64(c.rho[i]), 0.25 * rho0I) else: max(rho0I, 1e-6)
  let nuI = float64(muI) / rhoI
  let tAvg = 0.5 * (ti + tw)
  let kW = evalSootThermophoreticCoeff(thI, T(tAvg), muI)
  let gIW = float64(thI.wallDepositCoeff) * 2.0 * vi * vw * float64(-speciesWendlandGradOverR(r2, c.h)) * (float64(r2) / (rEff2 + float64(c.eps2)))
  kW * (nuI / max(tAvg, 1e-12)) * (ti - tw) * gIW

proc thSphPass1Worker[T: SomeFloat](startIdx, endIdx: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SootThermophoresisCtx[T]](user)
  for i in startIdx ..< endIdx:
    let thI = if c.isMultiphase: c.phases[int(c.phaseId[i])].sootThermophoresis else: c.singleTh
    if not thI.enabled:
      c.phi[i] = T(1)
      continue
    var outRate = 0.0
    template accF(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let u = thPairRate(c, i, j, thI)
        if u > 0.0: outRate += u
    if c.useSlab:
      let cnt = int(c.ffCnt[i]); let base = i * int(c.ffMax); let lim = min(cnt, int(c.ffMax))
      for k in 0 ..< lim: accF(c.ffSlab[base + k])
      if c.ffHasOv and cnt > int(c.ffMax):
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accF(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accF(c.ffIdx[e])
    if c.hasStatic:
      template accW(bIdx: int32) =
        let u = thWallRate(c, i, int(bIdx), thI)
        if u > 0.0: outRate += u
      if c.useSlab:
        let cnt = int(c.sbCnt[i]); let base = i * int(c.sbMax); let lim = min(cnt, int(c.sbMax))
        for k in 0 ..< lim: accW(c.sbSlab[base + k])
        if c.sbHasOv and cnt > int(c.sbMax):
          for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): accW(c.sbOvIdx[e])
      else:
        for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]): accW(c.sbIdx[e])
    let vi = thParticleVol(c, i)
    let denom = c.dt64 * outRate
    c.phi[i] = if denom > vi: T(vi / denom) else: T(1)

proc thSphPass2Worker[T: SomeFloat](startIdx, endIdx: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SootThermophoresisCtx[T]](user)
  for i in startIdx ..< endIdx:
    let thI = if c.isMultiphase: c.phases[int(c.phaseId[i])].sootThermophoresis else: c.singleTh
    if not thI.enabled:
      c.fvOut[i] = c.fvIn[i]
      continue
    var netVol = 0.0
    template accF(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let u = thPairRate(c, i, j, thI)
        if u > 0.0:
          netVol -= c.dt64 * float64(c.phi[i]) * u * float64(c.fvIn[i])
        elif u < 0.0:
          netVol -= c.dt64 * float64(c.phi[j]) * u * float64(c.fvIn[j])
    if c.useSlab:
      let cnt = int(c.ffCnt[i]); let base = i * int(c.ffMax); let lim = min(cnt, int(c.ffMax))
      for k in 0 ..< lim: accF(c.ffSlab[base + k])
      if c.ffHasOv and cnt > int(c.ffMax):
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accF(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accF(c.ffIdx[e])
    if c.hasStatic:
      template accW(bIdx: int32) =
        let u = thWallRate(c, i, int(bIdx), thI)
        if u > 0.0:
          netVol -= c.dt64 * float64(c.phi[i]) * u * float64(c.fvIn[i])
      if c.useSlab:
        let cnt = int(c.sbCnt[i]); let base = i * int(c.sbMax); let lim = min(cnt, int(c.sbMax))
        for k in 0 ..< lim: accW(c.sbSlab[base + k])
        if c.sbHasOv and cnt > int(c.sbMax):
          for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): accW(c.sbOvIdx[e])
      else:
        for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]): accW(c.sbIdx[e])
    let vi = thParticleVol(c, i)
    c.fvOut[i] = T(max(0.0, float64(c.fvIn[i]) + netVol / max(vi, 1e-30)))

proc applySootThermophoresisSubstep*[T: SomeFloat](
  f: var PbfFluidSystem[T]; dt: T; useSlab: bool; poolPtr: ptr ForkJoinPool = nil
) =
  ## Slice 34 (Trap 8): Deterministic 2-pass parallel flux-limited upwind SPH soot thermophoresis.
  ## Guarantees unconditional fv >= 0, exact discrete soot volume conservation, cold-wall fouling
  ## (Tw < Tg -> sbFoulVol > 0), hot-wall dust-free repulsion (Tw >= Tg -> 0), and bit-exact S==T1==T4==T8.
  let nf = f.pos.len
  if nf == 0 or dt <= T(0) or not f.hasActiveSootThermophoresis() or f.temp.len != nf:
    return
  if f.sootFv.len != nf:
    f.ensureSlice32SootState()
  let slabOk = useSlab and f.scratch.ffSlab.active and f.scratch.ffSlab.counts.len >= nf
  let csrOk = (not slabOk) and f.scratch.ffOff.len == nf + 1
  if not slabOk and not csrOk:
    return
  if f.scratch.thPhiBuf.len != nf: f.scratch.thPhiBuf.setLen(nf)
  if f.scratch.thFvNextBuf.len != nf: f.scratch.thFvNextBuf.setLen(nf)
  let ns = f.staticBoundaryPos.len
  let hasStatic = ns > 0 and f.staticBoundaryPsi.len == ns and f.staticBoundaryTemp.len == ns and
    ((slabOk and f.scratch.sbSlab.active and f.scratch.sbSlab.counts.len >= nf) or
     ((not slabOk) and f.scratch.sbOff.len == nf + 1))
  if hasStatic and f.sbFoulVol.len != ns:
    let old = f.sbFoulVol.len
    f.sbFoulVol.setLen(ns)
    for b in old ..< ns: f.sbFoulVol[b] = T(0)
  let isMulti = f.isMultiphase and f.pMass.len == nf and f.phaseId.len == nf and f.phases.len > 0
  let hasPred = f.scratch.predX.len >= nf and f.scratch.predY.len >= nf and f.scratch.predZ.len >= nf
  let hasRho = f.scratch.rho.len >= nf
  var ctx = SootThermophoresisCtx[T](
    nf: nf, ns: ns, dt64: float64(dt),
    h: f.kernel.h, h2: f.kernel.h * f.kernel.h, eps2: T(0.01) * f.kernel.h * f.kernel.h,
    mSingle: f.particleMass, rho0Single: f.cfg.restDensity, muSingle: f.cfg.rheology.viscosity,
    isMultiphase: isMulti, useSlab: slabOk, hasPred: hasPred, hasRho: hasRho, hasStatic: hasStatic,
    singleTh: f.cfg.sootThermophoresis,
    pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    px: if hasPred: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]) else: nil,
    py: if hasPred: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]) else: nil,
    pz: if hasPred: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]) else: nil,
    rho: if hasRho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]) else: nil,
    temp: cast[ptr UncheckedArray[T]](addr f.temp[0]),
    fvIn: cast[ptr UncheckedArray[T]](addr f.sootFv[0]),
    fvOut: cast[ptr UncheckedArray[T]](addr f.scratch.thFvNextBuf[0]),
    phi: cast[ptr UncheckedArray[T]](addr f.scratch.thPhiBuf[0]),
    pMass: if isMulti: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    phaseId: if isMulti: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if isMulti: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
  )
  if slabOk:
    ctx.ffHasOv = f.scratch.ffSlab.hasOverflow
    ctx.ffMax = f.scratch.ffSlab.maxSlab
    ctx.ffCnt = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0])
    ctx.ffSlab = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0])
    ctx.ffOvOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0])
    ctx.ffOvIdx = if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil
  else:
    ctx.ffOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0])
    ctx.ffIdx = if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil
  if hasStatic:
    ctx.sbPos = cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0])
    ctx.sbPsi = cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0])
    ctx.sbTemp = cast[ptr UncheckedArray[T]](addr f.staticBoundaryTemp[0])
    if slabOk:
      ctx.sbHasOv = f.scratch.sbSlab.hasOverflow
      ctx.sbMax = f.scratch.sbSlab.maxSlab
      ctx.sbCnt = cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0])
      ctx.sbSlab = cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0])
      ctx.sbOvOff = cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0])
      ctx.sbOvIdx = if f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil
    else:
      ctx.sbOff = cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0])
      ctx.sbIdx = if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil

  if poolPtr != nil:
    poolPtr[].parallelFor(nf, 64, thSphPass1Worker[T], addr ctx)
    poolPtr[].parallelFor(nf, 64, thSphPass2Worker[T], addr ctx)
  else:
    thSphPass1Worker[T](0, nf, addr ctx)
    thSphPass2Worker[T](0, nf, addr ctx)

  # Deterministic canonical-order cold-wall fouling accumulation (zero races, S==T1==T4==T8)
  if hasStatic:
    for i in 0 ..< nf:
      let thI = if isMulti: f.phases[int(f.phaseId[i])].sootThermophoresis else: f.cfg.sootThermophoresis
      if not thI.enabled: continue
      let phiI = float64(f.scratch.thPhiBuf[i])
      let fvI = float64(f.sootFv[i])
      if fvI <= 0.0: continue
      template depW(bIdx: int32) =
        let b = int(bIdx)
        let u = thWallRate(addr ctx, i, b, thI)
        if u > 0.0:
          f.sbFoulVol[b] = f.sbFoulVol[b] + T(ctx.dt64 * phiI * u * fvI)
      if slabOk:
        let cnt = int(ctx.sbCnt[i]); let base = i * int(ctx.sbMax); let lim = min(cnt, int(ctx.sbMax))
        for k in 0 ..< lim: depW(ctx.sbSlab[base + k])
        if ctx.sbHasOv and cnt > int(ctx.sbMax):
          for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): depW(ctx.sbOvIdx[e])
      else:
        for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): depW(ctx.sbIdx[e])

  for i in 0 ..< nf:
    f.sootFv[i] = f.scratch.thFvNextBuf[i]

# ==============================================================================
# Slice 35: Wall Soot Thermal/Burn-Off, Bubble-Cloud Acoustics & Secondary Bjerknes
# ==============================================================================

proc hasActiveWallSootThermal*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].wallSootThermal.enabled: return true
    return false
  f.cfg.wallSootThermal.enabled

proc hasActiveWallSootOxidation*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].wallSootOxidation.enabled: return true
    return false
  f.cfg.wallSootOxidation.enabled

proc hasActiveBubbleCloudAcoustics*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].bubbleCloudAcoustics.enabled: return true
    return false
  f.cfg.bubbleCloudAcoustics.enabled

proc hasActiveBjerknes*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].bjerknes.enabled: return true
    return false
  f.cfg.bjerknes.enabled

func bubbleCloudAcousticsDefOf*[T: SomeFloat](f: PbfFluidSystem[T]; i: int): BubbleCloudAcousticsDef[T] {.inline.} =
  if f.isMultiphase and f.phases.len > 0 and i < f.phaseId.len:
    f.phases[int(f.phaseId[i])].bubbleCloudAcoustics
  else:
    f.cfg.bubbleCloudAcoustics

func bjerknesDefOf*[T: SomeFloat](f: PbfFluidSystem[T]; i: int): BjerknesDef[T] {.inline.} =
  if f.isMultiphase and f.phases.len > 0 and i < f.phaseId.len:
    f.phases[int(f.phaseId[i])].bjerknes
  else:
    f.cfg.bjerknes

proc ensureSlice35BjerknesState*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let n = f.pos.len
  if f.cavVdotMean.len != n:
    let old = f.cavVdotMean.len
    f.cavVdotMean.setLen(n)
    for i in old ..< n: f.cavVdotMean[i] = T(0)
  if f.cavSMeanPrev.len != n:
    let old = f.cavSMeanPrev.len
    f.cavSMeanPrev.setLen(n)
    for i in old ..< n: f.cavSMeanPrev[i] = T(0)

type
  BurnOffSubstepCtx[T: SomeFloat] = object
    nf, ns: int
    dt64: float64
    h2, invRho0Ref, mSingle, rho0Single: T
    kernel: FluidKernel[T]
    isMultiphase, useSlab, sbHasOv, hasPred, hasRho: bool
    sbMax: int32
    oxCfg: WallSootOxidationDef[T]
    pos: ptr UncheckedArray[Vec3[T]]
    px, py, pz, rho, pMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi, sbTemp, sbFoulVol: ptr UncheckedArray[T]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    sbOff, sbIdx: ptr UncheckedArray[int32]
    fYO2, fCo, fCo2, fCombHeatJ: ptr UncheckedArray[T]
    wWsum, wYO2, wRho, wMO2Avail: ptr UncheckedArray[float64]
    wDmReq, wNuO2, wNuCo, wNuCo2, wDhOx: ptr UncheckedArray[float64]
    fPhi: ptr UncheckedArray[float64]

func burnWallKernelW[T: SomeFloat](c: ptr BurnOffSubstepCtx[T]; i, b: int): float64 {.inline.} =
  let xi = if c.hasPred: c.px[i] else: c.pos[i].x
  let yi = if c.hasPred: c.py[i] else: c.pos[i].y
  let zi = if c.hasPred: c.pz[i] else: c.pos[i].z
  let dx = xi - c.sbPos[b].x
  let dy = yi - c.sbPos[b].y
  let dz = zi - c.sbPos[b].z
  let r2 = dx * dx + dy * dy + dz * dz
  if r2 >= c.h2: return 0.0
  max(float64(c.kernel.evalW(sqrt(r2))), 0.0)

proc burnSubstepPass1bWorker[T: SomeFloat](startB, endB: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr BurnOffSubstepCtx[T]](user)
  let rhoC = max(float64(c.oxCfg.rhoCarbon), 1.0)
  for b in startB ..< endB:
    let vSolid = float64(c.sbFoulVol[b])
    let wSum = c.wWsum[b]
    if vSolid <= 0.0 or wSum <= 1e-30:
      c.wDmReq[b] = 0.0
      c.wNuO2[b] = 0.0; c.wNuCo[b] = 0.0; c.wNuCo2[b] = 0.0; c.wDhOx[b] = 0.0
      continue
    let yO2 = c.wYO2[b] / wSum
    let rhoG = c.wRho[b] / wSum
    let mO2Avail = c.wMO2Avail[b]
    let vb = max(float64(c.sbPsi[b]) * float64(c.invRho0Ref), 1e-18)
    let aPatch = pow(vb, 2.0 / 3.0)
    let br = evalArthurCoCo2Branching(float64(c.sbTemp[b]))
    let mDotAreal = float64(evalWallSootOxidationRate(c.oxCfg, c.sbTemp[b], T(yO2), T(rhoG), br))
    let mDotRaw = mDotAreal * aPatch
    if mDotRaw <= 0.0 or mO2Avail <= 1e-30:
      c.wDmReq[b] = 0.0
      c.wNuO2[b] = br.nuO2; c.wNuCo[b] = br.nuCo; c.wNuCo2[b] = br.nuCo2; c.wDhOx[b] = br.dhOx
      continue
    let lam = (br.nuO2 * mDotRaw) / mO2Avail
    let dmExp = mDotRaw * c.dt64 * evalOneMinusExpNegOverX(lam * c.dt64)
    c.wDmReq[b] = min(rhoC * vSolid, max(dmExp, 0.0))
    c.wNuO2[b] = br.nuO2; c.wNuCo[b] = br.nuCo; c.wNuCo2[b] = br.nuCo2; c.wDhOx[b] = br.dhOx

proc burnSubstepPass1cWorker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr BurnOffSubstepCtx[T]](user)
  for i in startI ..< endI:
    var drawO2 = 0.0
    template acc(bIdx: int32) =
      let b = int(bIdx)
      let wSum = c.wWsum[b]
      if wSum > 1e-30 and c.wDmReq[b] > 0.0:
        let w = burnWallKernelW(c, i, b)
        if w > 0.0:
          drawO2 += (w / wSum) * c.wDmReq[b] * c.wNuO2[b]
    if c.useSlab:
      let cnt = int(c.sbCnt[i]); let base = i * int(c.sbMax); let lim = min(cnt, int(c.sbMax))
      for k in 0 ..< lim: acc(c.sbSlab[base + k])
      if c.sbHasOv and cnt > int(c.sbMax):
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): acc(c.sbOvIdx[e])
    else:
      for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]): acc(c.sbIdx[e])
    let mi = float64(if c.isMultiphase: c.pMass[i] else: c.mSingle)
    let mO2I = mi * max(float64(c.fYO2[i]), 0.0)
    c.fPhi[i] = if drawO2 > mO2I and drawO2 > 1e-30: mO2I / drawO2 else: 1.0

proc burnSubstepPass2aWorker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr BurnOffSubstepCtx[T]](user)
  for i in startI ..< endI:
    let phiI = c.fPhi[i]
    let mi = float64(if c.isMultiphase: c.pMass[i] else: c.mSingle)
    let invM = 1.0 / max(mi, 1e-30)
    var dO2 = 0.0; var dCo = 0.0; var dCo2 = 0.0; var qJ = 0.0
    template acc(bIdx: int32) =
      let b = int(bIdx)
      let wSum = c.wWsum[b]
      if wSum > 1e-30 and c.wDmReq[b] > 0.0:
        let w = burnWallKernelW(c, i, b)
        if w > 0.0:
          let dmC = (w / wSum) * c.wDmReq[b] * phiI
          dO2 += dmC * c.wNuO2[b]
          dCo += dmC * c.wNuCo[b]
          dCo2 += dmC * c.wNuCo2[b]
          qJ += dmC * c.wDhOx[b]
    if c.useSlab:
      let cnt = int(c.sbCnt[i]); let base = i * int(c.sbMax); let lim = min(cnt, int(c.sbMax))
      for k in 0 ..< lim: acc(c.sbSlab[base + k])
      if c.sbHasOv and cnt > int(c.sbMax):
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): acc(c.sbOvIdx[e])
    else:
      for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]): acc(c.sbIdx[e])
    if dO2 > 0.0 or qJ > 0.0:
      c.fYO2[i] = T(max(0.0, float64(c.fYO2[i]) - dO2 * invM))
      c.fCo[i] = T(float64(c.fCo[i]) + dCo * invM)
      c.fCo2[i] = T(float64(c.fCo2[i]) + dCo2 * invM)
      c.fCombHeatJ[i] = T(float64(c.fCombHeatJ[i]) + qJ)

proc applyWallSootBurnOffSubstep*[T: SomeFloat](
  f: var PbfFluidSystem[T]; dt: T; useSlab: bool; poolPtr: ptr ForkJoinPool = nil
) =
  ## Slice 35 (Trap 3 & 4): Deterministic 2-pass parallel hot-wall oxidative soot burn-off
  ## over existing i -> b static-boundary neighbors (zero new neighbor lists, 0 B steady-state allocs).
  let nf = f.pos.len
  let ns = f.staticBoundaryPos.len
  if nf == 0 or ns == 0 or dt <= T(0) or not f.hasActiveWallSootOxidation():
    return
  if f.sbFoulVol.len != ns or f.staticBoundaryTemp.len != ns or f.staticBoundaryPsi.len != ns:
    return
  let slabOk = useSlab and f.scratch.sbSlab.active and f.scratch.sbSlab.counts.len >= nf
  let csrOk = (not slabOk) and f.scratch.sbOff.len == nf + 1
  if not slabOk and not csrOk:
    return
  # Ensure species & combHeatJ arrays
  template ensureZeroT(a: var seq[T]; n: int) =
    if a.len != n:
      let old = a.len
      a.setLen(n)
      for i in old ..< n: a[i] = T(0)
  ensureZeroT(f.oxFrac, nf)
  ensureZeroT(f.coFrac, nf)
  ensureZeroT(f.co2Frac, nf)
  ensureZeroT(f.combHeatJ, nf)
  # Trap 3: zero combHeatJ ONLY when gas-phase combustion did not already write it this substep
  if not (f.hasActiveSoot() or f.hasActiveTwoStepCombustion()):
    for i in 0 ..< nf: f.combHeatJ[i] = T(0)
  # Pre-allocate scratch buffers
  template ensureF64(a: var seq[float64]; n: int) =
    if a.len != n: a.setLen(n)
  ensureF64(f.scratch.burnWallWsum, ns)
  ensureF64(f.scratch.burnWallYO2, ns)
  ensureF64(f.scratch.burnWallRho, ns)
  ensureF64(f.scratch.burnWallMO2Avail, ns)
  ensureF64(f.scratch.burnWallDmReq, ns)
  ensureF64(f.scratch.burnWallNuO2, ns)
  ensureF64(f.scratch.burnWallNuCo, ns)
  ensureF64(f.scratch.burnWallNuCo2, ns)
  ensureF64(f.scratch.burnWallDhOx, ns)
  ensureF64(f.scratch.burnFluidPhi, nf)

  var oxCfg = f.cfg.wallSootOxidation
  if not oxCfg.enabled and f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].wallSootOxidation.enabled:
        oxCfg = f.phases[p].wallSootOxidation
        break
  if not oxCfg.enabled: return

  let isMulti = f.isMultiphase and f.pMass.len == nf and f.phaseId.len == nf and f.phases.len > 0
  let hasPred = f.scratch.predX.len >= nf and f.scratch.predY.len >= nf and f.scratch.predZ.len >= nf
  let hasRho = f.scratch.rho.len >= nf
  var ctx = BurnOffSubstepCtx[T](
    nf: nf, ns: ns, dt64: float64(dt),
    h2: f.kernel.h2,
    invRho0Ref: T(1) / max(f.cfg.restDensity, T(1e-12)),
    mSingle: f.particleMass, rho0Single: f.cfg.restDensity,
    kernel: f.kernel,
    isMultiphase: isMulti, useSlab: slabOk, hasPred: hasPred, hasRho: hasRho,
    oxCfg: oxCfg,
    pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    px: if hasPred: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]) else: nil,
    py: if hasPred: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]) else: nil,
    pz: if hasPred: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]) else: nil,
    rho: if hasRho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]) else: nil,
    pMass: if isMulti: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    phaseId: if isMulti: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if isMulti: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    sbPos: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]),
    sbPsi: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]),
    sbTemp: cast[ptr UncheckedArray[T]](addr f.staticBoundaryTemp[0]),
    sbFoulVol: cast[ptr UncheckedArray[T]](addr f.sbFoulVol[0]),
    fYO2: cast[ptr UncheckedArray[T]](addr f.oxFrac[0]),
    fCo: cast[ptr UncheckedArray[T]](addr f.coFrac[0]),
    fCo2: cast[ptr UncheckedArray[T]](addr f.co2Frac[0]),
    fCombHeatJ: cast[ptr UncheckedArray[T]](addr f.combHeatJ[0]),
    wWsum: cast[ptr UncheckedArray[float64]](addr f.scratch.burnWallWsum[0]),
    wYO2: cast[ptr UncheckedArray[float64]](addr f.scratch.burnWallYO2[0]),
    wRho: cast[ptr UncheckedArray[float64]](addr f.scratch.burnWallRho[0]),
    wMO2Avail: cast[ptr UncheckedArray[float64]](addr f.scratch.burnWallMO2Avail[0]),
    wDmReq: cast[ptr UncheckedArray[float64]](addr f.scratch.burnWallDmReq[0]),
    wNuO2: cast[ptr UncheckedArray[float64]](addr f.scratch.burnWallNuO2[0]),
    wNuCo: cast[ptr UncheckedArray[float64]](addr f.scratch.burnWallNuCo[0]),
    wNuCo2: cast[ptr UncheckedArray[float64]](addr f.scratch.burnWallNuCo2[0]),
    wDhOx: cast[ptr UncheckedArray[float64]](addr f.scratch.burnWallDhOx[0]),
    fPhi: cast[ptr UncheckedArray[float64]](addr f.scratch.burnFluidPhi[0]),
  )
  if slabOk:
    ctx.sbHasOv = f.scratch.sbSlab.hasOverflow
    ctx.sbMax = f.scratch.sbSlab.maxSlab
    ctx.sbCnt = cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0])
    ctx.sbSlab = cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0])
    ctx.sbOvOff = cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0])
    ctx.sbOvIdx = if f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil
  else:
    ctx.sbOff = cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0])
    ctx.sbIdx = if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil

  # Pass 1a: canonical i = 0..<nf gather into per-wall scratch (zero races, S==T1==T4==T8)
  for b in 0 ..< ns:
    ctx.wWsum[b] = 0.0; ctx.wYO2[b] = 0.0; ctx.wRho[b] = 0.0; ctx.wMO2Avail[b] = 0.0
  for i in 0 ..< nf:
    let yO = max(float64(ctx.fYO2[i]), 0.0)
    let rho0i = if isMulti: float64(f.phases[int(f.phaseId[i])].restDensity) else: float64(f.cfg.restDensity)
    let rG = if hasRho and ctx.rho[i] > T(0): float64(ctx.rho[i]) else: rho0i
    let mi = float64(if isMulti: f.pMass[i] else: f.particleMass)
    let mO = mi * yO
    template gather(bIdx: int32) =
      let b = int(bIdx)
      let w = burnWallKernelW(addr ctx, i, b)
      if w > 0.0:
        ctx.wWsum[b] += w
        ctx.wYO2[b] += w * yO
        ctx.wRho[b] += w * rG
        ctx.wMO2Avail[b] += mO
    if slabOk:
      let cnt = int(ctx.sbCnt[i]); let base = i * int(ctx.sbMax); let lim = min(cnt, int(ctx.sbMax))
      for k in 0 ..< lim: gather(ctx.sbSlab[base + k])
      if ctx.sbHasOv and cnt > int(ctx.sbMax):
        for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): gather(ctx.sbOvIdx[e])
    else:
      for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): gather(ctx.sbIdx[e])

  # Pass 1b, 1c, 2a (parallel)
  if poolPtr != nil:
    poolPtr[].parallelFor(ns, 16, burnSubstepPass1bWorker[T], addr ctx)
    poolPtr[].parallelFor(nf, 16, burnSubstepPass1cWorker[T], addr ctx)
    poolPtr[].parallelFor(nf, 16, burnSubstepPass2aWorker[T], addr ctx)
  else:
    burnSubstepPass1bWorker[T](0, ns, addr ctx)
    burnSubstepPass1cWorker[T](0, nf, addr ctx)
    burnSubstepPass2aWorker[T](0, nf, addr ctx)

  # Pass 2b: canonical i -> b wall volume decrement (zero races, S==T1==T4==T8)
  let invRhoC = 1.0 / max(float64(oxCfg.rhoCarbon), 1.0)
  for i in 0 ..< nf:
    let phiI = ctx.fPhi[i]
    template decW(bIdx: int32) =
      let b = int(bIdx)
      let wSum = ctx.wWsum[b]
      if wSum > 1e-30 and ctx.wDmReq[b] > 0.0:
        let w = burnWallKernelW(addr ctx, i, b)
        if w > 0.0:
          let dmC = (w / wSum) * ctx.wDmReq[b] * phiI
          f.sbFoulVol[b] = T(max(0.0, float64(f.sbFoulVol[b]) - dmC * invRhoC))
    if slabOk:
      let cnt = int(ctx.sbCnt[i]); let base = i * int(ctx.sbMax); let lim = min(cnt, int(ctx.sbMax))
      for k in 0 ..< lim: decW(ctx.sbSlab[base + k])
      if ctx.sbHasOv and cnt > int(ctx.sbMax):
        for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): decW(ctx.sbOvIdx[e])
    else:
      for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): decW(ctx.sbIdx[e])


proc hasActiveFlakeTransport*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].flakeTransport.enabled: return true
  f.cfg.flakeTransport.enabled

proc hasActiveWallSootSpallation*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].wallSootSpallation.enabled: return true
  f.cfg.wallSootSpallation.enabled

type
  SpallSubstepCtx[T: SomeFloat] = object
    nf, ns: int
    dt64, h64: float64
    h2, invRho0Ref, mSingle, rho0Single, muSingle: T
    kernel: FluidKernel[T]
    isMultiphase, useSlab, hasPred, hasNorm, hasTemp, hasRheoMu, hasPartFv, hasPartFvBins, sbHasOv: bool
    nFlakeBins: int
    flakeSpallFrac: array[MaxFlakeSizeBins, float64]
    sbMax: int32
    spCfg: WallSootSpallationDef[T]
    pos, vel, sbPos, sbNormal: ptr UncheckedArray[Vec3[T]]
    px, py, pz, pMass, sbPsi, sbTemp, sbFoulVol: ptr UncheckedArray[T]
    fTemp, rheoMuEff, sootFv, partFv: ptr UncheckedArray[T]
    partFvBins: ptr UncheckedArray[array[MaxFlakeSizeBins, T]]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    sbOff, sbIdx: ptr UncheckedArray[int32]
    wWsum, wTau, wTg, wDvSoot, wDvPart, fPhi: ptr UncheckedArray[float64]

func spallWallKernelW[T: SomeFloat](c: ptr SpallSubstepCtx[T]; i, b: int): float64 {.inline.} =
  let xi = if c.hasPred: c.px[i] else: c.pos[i].x
  let yi = if c.hasPred: c.py[i] else: c.pos[i].y
  let zi = if c.hasPred: c.pz[i] else: c.pos[i].z
  let dx = xi - c.sbPos[b].x; let dy = yi - c.sbPos[b].y; let dz = zi - c.sbPos[b].z
  let r2 = dx * dx + dy * dy + dz * dz
  if r2 >= c.h2: return 0.0
  float64(evalW(c.kernel, sqrt(r2)))

func spallLocalWallShear[T: SomeFloat](c: ptr SpallSubstepCtx[T]; i, b: int): float64 {.inline.} =
  let xi = if c.hasPred: c.px[i] else: c.pos[i].x
  let yi = if c.hasPred: c.py[i] else: c.pos[i].y
  let zi = if c.hasPred: c.pz[i] else: c.pos[i].z
  let dx = float64(xi - c.sbPos[b].x)
  let dy = float64(yi - c.sbPos[b].y)
  let dz = float64(zi - c.sbPos[b].z)
  let dist = sqrt(dx * dx + dy * dy + dz * dz)
  var nx = 0.0; var ny = 0.0; var nz = 0.0
  if c.hasNorm:
    let nb = c.sbNormal[b]
    let nL = sqrt(float64(nb.x)*float64(nb.x) + float64(nb.y)*float64(nb.y) + float64(nb.z)*float64(nb.z))
    if nL > 1e-6:
      nx = float64(nb.x) / nL; ny = float64(nb.y) / nL; nz = float64(nb.z) / nL
  if nx == 0.0 and ny == 0.0 and nz == 0.0:
    if dist > 1e-12:
      nx = dx / dist; ny = dy / dist; nz = dz / dist
    else:
      return 0.0
  let yMin = max(float64(c.spCfg.yMinFracH), 1e-3) * c.h64
  let yn = max(abs(dx * nx + dy * ny + dz * nz), yMin)
  let v = c.vel[i]
  let vn = float64(v.x) * nx + float64(v.y) * ny + float64(v.z) * nz
  let vtx = float64(v.x) - vn * nx
  let vty = float64(v.y) - vn * ny
  let vtz = float64(v.z) - vn * nz
  let vt = sqrt(vtx * vtx + vty * vty + vtz * vtz)
  let muFallback =
    if c.isMultiphase: max(float64(c.phases[int(c.phaseId[i])].rheology.viscosity), 0.0)
    else: max(float64(c.muSingle), 0.0)
  let muI =
    if c.hasRheoMu and float64(c.rheoMuEff[i]) > 0.0: float64(c.rheoMuEff[i])
    else: muFallback
  let rho0i =
    if c.isMultiphase: max(float64(c.phases[int(c.phaseId[i])].restDensity), 1e-9)
    else: max(float64(c.rho0Single), 1e-9)
  muI * (vt / yn) + 0.5 * max(float64(c.spCfg.cTurbFriction), 0.0) * rho0i * vt * vt

proc spallSubstepPass1bWorker[T: SomeFloat](startB, endB: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SpallSubstepCtx[T]](user)
  for b in startB ..< endB:
    let ws = c.wWsum[b]
    let vS = float64(c.sbFoulVol[b])
    if ws <= 1e-30 or vS <= 0.0:
      c.wDvSoot[b] = 0.0; c.wDvPart[b] = 0.0
      continue
    let tauW = c.wTau[b] / ws
    let dT = if c.hasTemp: abs(c.wTg[b] / ws - float64(c.sbTemp[b])) else: 0.0
    let vb = max(float64(c.sbPsi[b]) * float64(c.invRho0Ref), 1e-18)
    let aPatch = pow(vb, 2.0 / 3.0)
    let r = evalWallSootSpallationStep(c.spCfg, vS, aPatch, tauW, dT, c.dt64)
    c.wDvSoot[b] = r.dvSoot
    c.wDvPart[b] = r.dvPart

proc spallSubstepPass1cWorker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SpallSubstepCtx[T]](user)
  let fvCap = clamp(float64(c.spCfg.fvCap), 1e-6, 0.999)
  for i in startI ..< endI:
    var inTot = 0.0
    template acc(bIdx: int32) =
      let b = int(bIdx)
      let ws = c.wWsum[b]
      if ws > 1e-30:
        let dvB = c.wDvSoot[b] + c.wDvPart[b]
        if dvB > 0.0:
          let w = spallWallKernelW(c, i, b)
          if w > 0.0:
            inTot += (w / ws) * dvB
    if c.useSlab:
      let cnt = int(c.sbCnt[i]); let base = i * int(c.sbMax); let lim = min(cnt, int(c.sbMax))
      for k in 0 ..< lim: acc(c.sbSlab[base + k])
      if c.sbHasOv and cnt > int(c.sbMax):
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): acc(c.sbOvIdx[e])
    else:
      for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]): acc(c.sbIdx[e])
    if inTot <= 0.0:
      c.fPhi[i] = 1.0
    else:
      let mi = float64(if c.isMultiphase: c.pMass[i] else: c.mSingle)
      let rho0i = max(float64(if c.isMultiphase: c.phases[int(c.phaseId[i])].restDensity else: c.rho0Single), 1e-12)
      let vi = max(mi / rho0i, 1e-18)
      let curFv = float64(c.sootFv[i]) + (if c.hasPartFv: float64(c.partFv[i]) else: 0.0)
      c.fPhi[i] = min(1.0, (vi * max(0.0, fvCap - curFv)) / inTot)

proc spallSubstepPass2aWorker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SpallSubstepCtx[T]](user)
  let rhoC = max(float64(c.spCfg.rhoCarbon), 1.0)
  for i in startI ..< endI:
    let phi = c.fPhi[i]
    if phi <= 0.0: continue
    var dS = 0.0; var dP = 0.0
    template acc(bIdx: int32) =
      let b = int(bIdx)
      let ws = c.wWsum[b]
      if ws > 1e-30:
        let w = spallWallKernelW(c, i, b)
        if w > 0.0:
          let frac = (w / ws) * phi
          dS += frac * c.wDvSoot[b]
          dP += frac * c.wDvPart[b]
    if c.useSlab:
      let cnt = int(c.sbCnt[i]); let base = i * int(c.sbMax); let lim = min(cnt, int(c.sbMax))
      for k in 0 ..< lim: acc(c.sbSlab[base + k])
      if c.sbHasOv and cnt > int(c.sbMax):
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): acc(c.sbOvIdx[e])
    else:
      for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]): acc(c.sbIdx[e])
    let dTot = dS + dP
    if dTot <= 0.0: continue
    let mi = float64(if c.isMultiphase: c.pMass[i] else: c.mSingle)
    let rho0i = max(float64(if c.isMultiphase: c.phases[int(c.phaseId[i])].restDensity else: c.rho0Single), 1e-12)
    let vi = max(mi / rho0i, 1e-18)
    let curFv = float64(c.sootFv[i]) + (if c.hasPartFv: float64(c.partFv[i]) else: 0.0)
    let mOld = mi + rhoC * vi * curFv
    c.sootFv[i] = T(float64(c.sootFv[i]) + dS / vi)
    if c.hasPartFv:
      let dPartFv = dP / vi
      if c.hasPartFvBins:
        var pSum = 0.0
        for k in 0 ..< c.nFlakeBins:
          let nv = float64(c.partFvBins[i][k]) + dPartFv * c.flakeSpallFrac[k]
          c.partFvBins[i][k] = T(nv)
          pSum += nv
        c.partFv[i] = T(pSum)
      else:
        c.partFv[i] = T(float64(c.partFv[i]) + dPartFv)
    else:
      c.sootFv[i] = T(float64(c.sootFv[i]) + dP / vi)
    if c.spCfg.applyDragImpulse:
      let dm = rhoC * dTot
      let scale = T(mOld / (mOld + dm))
      c.vel[i] = c.vel[i] * scale

proc applyWallSootSpallationSubstep*[T: SomeFloat](
  f: var PbfFluidSystem[T]; dt: T; useSlab: bool; poolPtr: ptr ForkJoinPool = nil
) =
  ## Slice 36: Deterministic 2-pass parallel wall-cake mechanical shear erosion,
  ## flake spallation & thermal-shock delamination over existing i -> b static-boundary
  ## neighbors (zero new neighbor lists, 0 B steady-state allocs, S==T1==T4==T8).
  let nf = f.pos.len
  let ns = f.staticBoundaryPos.len
  if nf == 0 or ns == 0 or dt <= T(0) or not f.hasActiveWallSootSpallation():
    return
  if f.sbFoulVol.len != ns or f.staticBoundaryPsi.len != ns:
    return
  let slabOk = useSlab and f.scratch.sbSlab.active and f.scratch.sbSlab.counts.len >= nf
  let csrOk = (not slabOk) and f.scratch.sbOff.len == nf + 1
  if not slabOk and not csrOk:
    return
  var spCfg = f.cfg.wallSootSpallation
  if not spCfg.enabled and f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].wallSootSpallation.enabled:
        spCfg = f.phases[p].wallSootSpallation
        break
  if not spCfg.enabled: return

  # Trap 2: lazily allocate sootFv (and partFv when routed) on pre-fouled clean fluid
  if f.sootFv.len != nf:
    let old = f.sootFv.len
    f.sootFv.setLen(nf)
    for i in old ..< nf: f.sootFv[i] = T(0)
  let needPart = float64(spCfg.fineToPartFrac) > 0.0 or float64(spCfg.flakeToPartFrac) > 0.0
  if needPart and f.partFv.len != nf:
    let old = f.partFv.len
    f.partFv.setLen(nf)
    for i in old ..< nf: f.partFv[i] = T(0)

  template ensureF64(a: var seq[float64]; n: int) =
    if a.len != n: a.setLen(n)
  ensureF64(f.scratch.spallWallWsum, ns)
  ensureF64(f.scratch.spallWallTau, ns)
  ensureF64(f.scratch.spallWallTg, ns)
  ensureF64(f.scratch.spallWallDvSoot, ns)
  ensureF64(f.scratch.spallWallDvPart, ns)
  ensureF64(f.scratch.spallFluidPhi, nf)

  let isMulti = f.isMultiphase and f.pMass.len == nf and f.phaseId.len == nf and f.phases.len > 0
  let hasPred = f.scratch.predX.len >= nf and f.scratch.predY.len >= nf and f.scratch.predZ.len >= nf
  let hasNorm = f.staticBoundaryNormal.len == ns
  let hasTemp = spCfg.enableThermalShock and f.staticBoundaryTemp.len == ns and f.temp.len == nf
  let hasRheoMu = f.scratch.rheoMuEff.len >= nf
  let hasPartFv = f.partFv.len == nf
  var nFlakeBins = 1
  var flakeSpallFrac: array[MaxFlakeSizeBins, float64]
  flakeSpallFrac[0] = 1.0
  if hasPartFv and f.hasActiveFlakeTransport():
    var flCfgTmp = f.cfg.flakeTransport
    if not flCfgTmp.enabled and f.isMultiphase and f.phases.len > 0:
      for p in 0 ..< f.phases.len:
        if f.phases[p].flakeTransport.enabled:
          flCfgTmp = f.phases[p].flakeTransport
          break
    nFlakeBins = clamp(flCfgTmp.nBins, 1, MaxFlakeSizeBins)
    if nFlakeBins > 1:
      var fracSum = 0.0
      for k in 0 ..< nFlakeBins: fracSum += max(float64(flCfgTmp.bins[k].spallFrac), 0.0)
      if fracSum > 1e-30:
        for k in 0 ..< nFlakeBins: flakeSpallFrac[k] = max(float64(flCfgTmp.bins[k].spallFrac), 0.0) / fracSum
      else:
        for k in 0 ..< nFlakeBins: flakeSpallFrac[k] = 1.0 / float64(nFlakeBins)
      if f.partFvBins.len != nf:
        f.partFvBins.setLen(nf)
        for i in 0 ..< nf:
          let a0 = max(float64(f.partFv[i]), 0.0)
          for k in 0 ..< MaxFlakeSizeBins:
            f.partFvBins[i][k] = if k < nFlakeBins: T(a0 * flakeSpallFrac[k]) else: T(0)
  let hasPartFvBins = hasPartFv and nFlakeBins > 1 and f.partFvBins.len == nf

  var ctx = SpallSubstepCtx[T](
    nf: nf, ns: ns, dt64: float64(dt), h64: float64(f.kernel.h),
    h2: f.kernel.h2,
    invRho0Ref: T(1) / max(f.cfg.restDensity, T(1e-12)),
    mSingle: f.particleMass, rho0Single: f.cfg.restDensity, muSingle: f.cfg.rheology.viscosity,
    kernel: f.kernel,
    isMultiphase: isMulti, useSlab: slabOk, hasPred: hasPred, hasNorm: hasNorm,
    hasTemp: hasTemp, hasRheoMu: hasRheoMu, hasPartFv: hasPartFv,
    hasPartFvBins: hasPartFvBins, nFlakeBins: nFlakeBins, flakeSpallFrac: flakeSpallFrac,
    spCfg: spCfg,
    pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    vel: cast[ptr UncheckedArray[Vec3[T]]](addr f.vel[0]),
    sbPos: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]),
    sbNormal: if hasNorm: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryNormal[0]) else: nil,
    px: if hasPred: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]) else: nil,
    py: if hasPred: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]) else: nil,
    pz: if hasPred: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]) else: nil,
    pMass: if isMulti: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    sbPsi: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]),
    sbTemp: if hasTemp: cast[ptr UncheckedArray[T]](addr f.staticBoundaryTemp[0]) else: nil,
    sbFoulVol: cast[ptr UncheckedArray[T]](addr f.sbFoulVol[0]),
    fTemp: if hasTemp: cast[ptr UncheckedArray[T]](addr f.temp[0]) else: nil,
    rheoMuEff: if hasRheoMu: cast[ptr UncheckedArray[T]](addr f.scratch.rheoMuEff[0]) else: nil,
    sootFv: cast[ptr UncheckedArray[T]](addr f.sootFv[0]),
    partFv: if hasPartFv: cast[ptr UncheckedArray[T]](addr f.partFv[0]) else: nil,
    partFvBins: if hasPartFvBins: cast[ptr UncheckedArray[array[MaxFlakeSizeBins, T]]](addr f.partFvBins[0]) else: nil,
    phaseId: if isMulti: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if isMulti: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    wWsum: cast[ptr UncheckedArray[float64]](addr f.scratch.spallWallWsum[0]),
    wTau: cast[ptr UncheckedArray[float64]](addr f.scratch.spallWallTau[0]),
    wTg: cast[ptr UncheckedArray[float64]](addr f.scratch.spallWallTg[0]),
    wDvSoot: cast[ptr UncheckedArray[float64]](addr f.scratch.spallWallDvSoot[0]),
    wDvPart: cast[ptr UncheckedArray[float64]](addr f.scratch.spallWallDvPart[0]),
    fPhi: cast[ptr UncheckedArray[float64]](addr f.scratch.spallFluidPhi[0]),
  )
  if slabOk:
    ctx.sbHasOv = f.scratch.sbSlab.hasOverflow
    ctx.sbMax = f.scratch.sbSlab.maxSlab
    ctx.sbCnt = cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0])
    ctx.sbSlab = cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0])
    ctx.sbOvOff = cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0])
    ctx.sbOvIdx = if f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil
  else:
    ctx.sbOff = cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0])
    ctx.sbIdx = if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil

  for b in 0 ..< ns:
    ctx.wWsum[b] = 0.0; ctx.wTau[b] = 0.0; ctx.wTg[b] = 0.0
  for i in 0 ..< nf:
    let tI = if hasTemp: float64(ctx.fTemp[i]) else: 0.0
    template gather(bIdx: int32) =
      let b = int(bIdx)
      let w = spallWallKernelW(addr ctx, i, b)
      if w > 0.0:
        ctx.wWsum[b] += w
        ctx.wTau[b] += w * spallLocalWallShear(addr ctx, i, b)
        if hasTemp: ctx.wTg[b] += w * tI
    if slabOk:
      let cnt = int(ctx.sbCnt[i]); let base = i * int(ctx.sbMax); let lim = min(cnt, int(ctx.sbMax))
      for k in 0 ..< lim: gather(ctx.sbSlab[base + k])
      if ctx.sbHasOv and cnt > int(ctx.sbMax):
        for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): gather(ctx.sbOvIdx[e])
    else:
      for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): gather(ctx.sbIdx[e])

  if poolPtr != nil:
    poolPtr[].parallelFor(ns, 16, spallSubstepPass1bWorker[T], addr ctx)
    poolPtr[].parallelFor(nf, 16, spallSubstepPass1cWorker[T], addr ctx)
    poolPtr[].parallelFor(nf, 16, spallSubstepPass2aWorker[T], addr ctx)
  else:
    spallSubstepPass1bWorker[T](0, ns, addr ctx)
    spallSubstepPass1cWorker[T](0, nf, addr ctx)
    spallSubstepPass2aWorker[T](0, nf, addr ctx)

  for i in 0 ..< nf:
    let phi = ctx.fPhi[i]
    if phi <= 0.0: continue
    template decW(bIdx: int32) =
      let b = int(bIdx)
      let ws = ctx.wWsum[b]
      if ws > 1e-30:
        let dvB = ctx.wDvSoot[b] + ctx.wDvPart[b]
        if dvB > 0.0:
          let w = spallWallKernelW(addr ctx, i, b)
          if w > 0.0:
            let acc = (w / ws) * phi * dvB
            f.sbFoulVol[b] = T(max(0.0, float64(f.sbFoulVol[b]) - acc))
    if slabOk:
      let cnt = int(ctx.sbCnt[i]); let base = i * int(ctx.sbMax); let lim = min(cnt, int(ctx.sbMax))
      for k in 0 ..< lim: decW(ctx.sbSlab[base + k])
      if ctx.sbHasOv and cnt > int(ctx.sbMax):
        for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): decW(ctx.sbOvIdx[e])
    else:
      for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): decW(ctx.sbIdx[e])

type
  FlakeSubstepCtx[T: SomeFloat] = object
    nf, ns, binIdx, nBins: int
    dt64, h64, gMag, vTermInf, nRz, rhoP, dP: float64
    gHatX, gHatY, gHatZ: float64
    h2, invRho0Ref, mSingle, rho0Single, muSingle: T
    kernel: FluidKernel[T]
    isMultiphase, useSlab, hasPred, hasNorm, hasTemp, hasRheoMu: bool
    useBins, hasFreshSpallTau, ffHasOv, sbHasOv: bool
    ffMax, sbMax: int32
    flCfg: FlakeTransportDef[T]
    pos, vel, sbPos, sbNormal: ptr UncheckedArray[Vec3[T]]
    px, py, pz, pMass, sbPsi, sbTemp, sbFoulVol: ptr UncheckedArray[T]
    sbBedBins: ptr UncheckedArray[array[MaxFlakeSizeBins, T]]
    rheoMuEff, partFv: ptr UncheckedArray[T]
    partFvBins: ptr UncheckedArray[array[MaxFlakeSizeBins, T]]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    ffCnt, ffSlab, ffOvOff, ffOvIdx, ffOff, ffIdx: ptr UncheckedArray[int32]
    sbCnt, sbSlab, sbOvOff, sbOvIdx, sbOff, sbIdx: ptr UncheckedArray[int32]
    spallWsum, spallTau: ptr UncheckedArray[float64]
    vpmX, vpmY, vpmZ, scale, wallDepI, newAlpha: ptr UncheckedArray[float64]

func flakeWendlandGradOverR(r2, h: float64): float64 {.inline.} =
  let h2 = h * h
  if r2 >= h2 or r2 <= 1e-24 or h <= 0.0: return 0.0
  let q = sqrt(r2) / h
  let omq = 1.0 - q
  let sigma = 21.0 / (2.0 * PI * h * h * h)
  sigma * (20.0 * omq * omq * omq) / (h * h)

func flakeWallKernelW[T: SomeFloat](c: ptr FlakeSubstepCtx[T]; i, b: int): float64 {.inline.} =
  let xi = if c.hasPred: c.px[i] else: c.pos[i].x
  let yi = if c.hasPred: c.py[i] else: c.pos[i].y
  let zi = if c.hasPred: c.pz[i] else: c.pos[i].z
  let dx = xi - c.sbPos[b].x; let dy = yi - c.sbPos[b].y; let dz = zi - c.sbPos[b].z
  let r2 = dx * dx + dy * dy + dz * dz
  if r2 >= c.h2: return 0.0
  float64(evalW(c.kernel, sqrt(r2)))

func flakeLocalWallShear[T: SomeFloat](c: ptr FlakeSubstepCtx[T]; i, b: int): float64 {.inline.} =
  if c.hasFreshSpallTau and c.spallWsum[b] > 1e-30:
    return max(c.spallTau[b] / c.spallWsum[b], 0.0)
  let xi = if c.hasPred: c.px[i] else: c.pos[i].x
  let yi = if c.hasPred: c.py[i] else: c.pos[i].y
  let zi = if c.hasPred: c.pz[i] else: c.pos[i].z
  let dx = float64(xi - c.sbPos[b].x)
  let dy = float64(yi - c.sbPos[b].y)
  let dz = float64(zi - c.sbPos[b].z)
  let dist = sqrt(dx * dx + dy * dy + dz * dz)
  var nx = 0.0; var ny = 0.0; var nz = 0.0
  if c.hasNorm:
    let nb = c.sbNormal[b]
    let nL = sqrt(float64(nb.x)*float64(nb.x) + float64(nb.y)*float64(nb.y) + float64(nb.z)*float64(nb.z))
    if nL > 1e-6:
      nx = float64(nb.x) / nL; ny = float64(nb.y) / nL; nz = float64(nb.z) / nL
  if nx == 0.0 and ny == 0.0 and nz == 0.0:
    if dist > 1e-12:
      nx = dx / dist; ny = dy / dist; nz = dz / dist
    else:
      return 0.0
  let yn = max(abs(dx * nx + dy * ny + dz * nz), 0.1 * c.h64)
  let v = c.vel[i]
  let vn = float64(v.x) * nx + float64(v.y) * ny + float64(v.z) * nz
  let vtx = float64(v.x) - vn * nx
  let vty = float64(v.y) - vn * ny
  let vtz = float64(v.z) - vn * nz
  let vt = sqrt(vtx * vtx + vty * vty + vtz * vtz)
  let muFallback =
    if c.isMultiphase: max(float64(c.phases[int(c.phaseId[i])].rheology.viscosity), 0.0)
    else: max(float64(c.muSingle), 0.0)
  let muI =
    if c.hasRheoMu and float64(c.rheoMuEff[i]) > 0.0: float64(c.rheoMuEff[i])
    else: muFallback
  let rho0i =
    if c.isMultiphase: max(float64(c.phases[int(c.phaseId[i])].restDensity), 1e-9)
    else: max(float64(c.rho0Single), 1e-9)
  muI * (vt / yn) + 0.5 * max(float64(c.flCfg.cTurbFriction), 0.0) * rho0i * vt * vt

func flakeWallNormal[T: SomeFloat](c: ptr FlakeSubstepCtx[T]; i, b: int): tuple[nx, ny, nz: float64] {.inline.} =
  if c.hasNorm:
    let nb = c.sbNormal[b]
    let nL = sqrt(float64(nb.x)*float64(nb.x) + float64(nb.y)*float64(nb.y) + float64(nb.z)*float64(nb.z))
    if nL > 1e-6:
      return (float64(nb.x) / nL, float64(nb.y) / nL, float64(nb.z) / nL)
  let xi = if c.hasPred: c.px[i] else: c.pos[i].x
  let yi = if c.hasPred: c.py[i] else: c.pos[i].y
  let zi = if c.hasPred: c.pz[i] else: c.pos[i].z
  let dx = float64(xi - c.sbPos[b].x)
  let dy = float64(yi - c.sbPos[b].y)
  let dz = float64(zi - c.sbPos[b].z)
  let dist = sqrt(dx * dx + dy * dy + dz * dz)
  if dist > 1e-12: (dx / dist, dy / dist, dz / dist) else: (0.0, 0.0, 0.0)

proc flakePass0Worker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr FlakeSubstepCtx[T]](user)
  let ap = float64(c.flCfg.alphaPack)
  for i in startI ..< endI:
    var aTot = 0.0
    if c.useBins:
      for k in 0 ..< c.nBins: aTot += max(float64(c.partFvBins[i][k]), 0.0)
    else:
      aTot = max(float64(c.partFv[i]), 0.0)
    let rho0i =
      if c.isMultiphase: max(float64(c.phases[int(c.phaseId[i])].restDensity), 1e-9)
      else: max(float64(c.rho0Single), 1e-9)
    let vScal = evalFlakeDriftVelScalar(c.vTermInf, c.rhoP, rho0i, aTot, ap, c.nRz)
    c.vpmX[i] = vScal * c.gHatX
    c.vpmY[i] = vScal * c.gHatY
    c.vpmZ[i] = vScal * c.gHatZ

proc flakePass1Worker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr FlakeSubstepCtx[T]](user)
  for i in startI ..< endI:
    let ai = if c.useBins: max(float64(c.partFvBins[i][c.binIdx]), 0.0) else: max(float64(c.partFv[i]), 0.0)
    let mi = float64(if c.isMultiphase: c.pMass[i] else: c.mSingle)
    let rho0i = max(float64(if c.isMultiphase: c.phases[int(c.phaseId[i])].restDensity else: c.rho0Single), 1e-12)
    let vi = max(mi / rho0i, 1e-18)
    if ai <= 0.0:
      c.scale[i] = 1.0
      c.wallDepI[i] = 0.0
      continue
    let xi = float64(if c.hasPred: c.px[i] else: c.pos[i].x)
    let yi = float64(if c.hasPred: c.py[i] else: c.pos[i].y)
    let zi = float64(if c.hasPred: c.pz[i] else: c.pos[i].z)
    var outFluid = 0.0
    template accF(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let xj = float64(if c.hasPred: c.px[j] else: c.pos[j].x)
        let yj = float64(if c.hasPred: c.py[j] else: c.pos[j].y)
        let zj = float64(if c.hasPred: c.pz[j] else: c.pos[j].z)
        let dx = xj - xi; let dy = yj - yi; let dz = zj - zi
        let wgr = flakeWendlandGradOverR(dx * dx + dy * dy + dz * dz, c.h64)
        if wgr > 0.0:
          let mj = float64(if c.isMultiphase: c.pMass[j] else: c.mSingle)
          let rho0j = max(float64(if c.isMultiphase: c.phases[int(c.phaseId[j])].restDensity else: c.rho0Single), 1e-12)
          let vj = max(mj / rho0j, 1e-18)
          let vx = 0.5 * (c.vpmX[i] + c.vpmX[j])
          let vy = 0.5 * (c.vpmY[i] + c.vpmY[j])
          let vz = 0.5 * (c.vpmZ[i] + c.vpmZ[j])
          let uij = 2.0 * vi * vj * wgr * (vx * dx + vy * dy + vz * dz)
          if uij > 0.0:
            outFluid += uij * ai
    if c.useSlab:
      let cnt = int(c.ffCnt[i]); let base = i * int(c.ffMax); let lim = min(cnt, int(c.ffMax))
      for k in 0 ..< lim: accF(c.ffSlab[base + k])
      if c.ffHasOv and cnt > int(c.ffMax):
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accF(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accF(c.ffIdx[e])

    var outWall = 0.0
    if c.flCfg.enableRedeposition and c.ns > 0:
      var wSum = 0.0
      template accWsum(bIdx: int32) =
        wSum += flakeWallKernelW(c, i, int(bIdx))
      if c.useSlab:
        let cnt = int(c.sbCnt[i]); let base = i * int(c.sbMax); let lim = min(cnt, int(c.sbMax))
        for k in 0 ..< lim: accWsum(c.sbSlab[base + k])
        if c.sbHasOv and cnt > int(c.sbMax):
          for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): accWsum(c.sbOvIdx[e])
      else:
        for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]): accWsum(c.sbIdx[e])
      if wSum > 1e-30:
        let muFallback =
          if c.isMultiphase: max(float64(c.phases[int(c.phaseId[i])].rheology.viscosity), 1e-9)
          else: max(float64(c.muSingle), 1e-9)
        let muI =
          if c.hasRheoMu and float64(c.rheoMuEff[i]) > 0.0: float64(c.rheoMuEff[i])
          else: muFallback
        template accWall(bIdx: int32) =
          let b = int(bIdx)
          let w = flakeWallKernelW(c, i, b)
          if w > 0.0:
            let nrm = flakeWallNormal(c, i, b)
            let vn = -(c.vpmX[i] * nrm.nx + c.vpmY[i] * nrm.ny + c.vpmZ[i] * nrm.nz)
            let tauW = flakeLocalWallShear(c, i, b)
            let vTurb = float64(c.flCfg.kTurbDep) * evalWoodTurbImpactionVel(c.rhoP, c.dP, rho0i, muI, tauW)
            let vDep = max(vn, 0.0) + vTurb
            let tW = if c.hasTemp: float64(c.sbTemp[b]) else: float64(c.flCfg.tWallStickRef)
            let pStick = evalFlakeWallStickingProb(c.flCfg, tauW, tW)
            let vb = max(float64(c.sbPsi[b]) * float64(c.invRho0Ref), 1e-18)
            let aPatch = pow(vb, 2.0 / 3.0)
            outWall += (w / wSum) * aPatch * vDep * pStick * ai
        if c.useSlab:
          let cnt = int(c.sbCnt[i]); let base = i * int(c.sbMax); let lim = min(cnt, int(c.sbMax))
          for k in 0 ..< lim: accWall(c.sbSlab[base + k])
          if c.sbHasOv and cnt > int(c.sbMax):
            for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]): accWall(c.sbOvIdx[e])
        else:
          for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]): accWall(c.sbIdx[e])

    let outTot = outFluid + outWall
    let capVol = vi * ai
    let sc = if c.dt64 * outTot > capVol and outTot > 1e-30: capVol / (c.dt64 * outTot) else: 1.0
    c.scale[i] = sc
    c.wallDepI[i] = c.dt64 * outWall * sc

proc flakePass2aWorker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr FlakeSubstepCtx[T]](user)
  for i in startI ..< endI:
    let ai = if c.useBins: max(float64(c.partFvBins[i][c.binIdx]), 0.0) else: max(float64(c.partFv[i]), 0.0)
    let mi = float64(if c.isMultiphase: c.pMass[i] else: c.mSingle)
    let rho0i = max(float64(if c.isMultiphase: c.phases[int(c.phaseId[i])].restDensity else: c.rho0Single), 1e-12)
    let vi = max(mi / rho0i, 1e-18)
    let xi = float64(if c.hasPred: c.px[i] else: c.pos[i].x)
    let yi = float64(if c.hasPred: c.py[i] else: c.pos[i].y)
    let zi = float64(if c.hasPred: c.pz[i] else: c.pos[i].z)
    var netVol = -c.wallDepI[i]
    template accFlux(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let xj = float64(if c.hasPred: c.px[j] else: c.pos[j].x)
        let yj = float64(if c.hasPred: c.py[j] else: c.pos[j].y)
        let zj = float64(if c.hasPred: c.pz[j] else: c.pos[j].z)
        let dx = xj - xi; let dy = yj - yi; let dz = zj - zi
        let wgr = flakeWendlandGradOverR(dx * dx + dy * dy + dz * dz, c.h64)
        if wgr > 0.0:
          let mj = float64(if c.isMultiphase: c.pMass[j] else: c.mSingle)
          let rho0j = max(float64(if c.isMultiphase: c.phases[int(c.phaseId[j])].restDensity else: c.rho0Single), 1e-12)
          let vj = max(mj / rho0j, 1e-18)
          let vx = 0.5 * (c.vpmX[i] + c.vpmX[j])
          let vy = 0.5 * (c.vpmY[i] + c.vpmY[j])
          let vz = 0.5 * (c.vpmZ[i] + c.vpmZ[j])
          let uij = 2.0 * vi * vj * wgr * (vx * dx + vy * dy + vz * dz)
          if uij > 0.0:
            netVol -= c.dt64 * uij * ai * c.scale[i]
          elif uij < 0.0:
            let aj = if c.useBins: max(float64(c.partFvBins[j][c.binIdx]), 0.0) else: max(float64(c.partFv[j]), 0.0)
            netVol += c.dt64 * (-uij) * aj * c.scale[j]
    if c.useSlab:
      let cnt = int(c.ffCnt[i]); let base = i * int(c.ffMax); let lim = min(cnt, int(c.ffMax))
      for k in 0 ..< lim: accFlux(c.ffSlab[base + k])
      if c.ffHasOv and cnt > int(c.ffMax):
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accFlux(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accFlux(c.ffIdx[e])
    c.newAlpha[i] = max(0.0, ai + netVol / vi)

proc applyFlakeTransportSubstep*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  dt: T;
  gravity: Vec3[T];
  useSlab: bool;
  hasFreshSpallTau: bool = false;
  poolPtr: ptr ForkJoinPool = nil;
) =
  ## Slice 37: Deterministic 2-pass parallel upwind SPH flake drift-flux settling,
  ## polydisperse sorting (1..4 bins), and Wood/quiescent wall re-deposition into
  ## sbFoulVol with unified positivity flux limiter and bit-exact S == T1 == T4 == T8.
  let nf = f.pos.len
  if nf == 0 or dt <= T(0) or not f.hasActiveFlakeTransport():
    return
  if f.partFv.len != nf:
    return
  let slabOk = useSlab and f.scratch.ffSlab.active and f.scratch.ffSlab.counts.len >= nf
  let csrOk = (not slabOk) and f.scratch.ffOff.len == nf + 1
  if not slabOk and not csrOk:
    return
  var flCfg = f.cfg.flakeTransport
  if not flCfg.enabled and f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].flakeTransport.enabled:
        flCfg = f.phases[p].flakeTransport
        break
  if not flCfg.enabled: return

  let nBins = clamp(flCfg.nBins, 1, MaxFlakeSizeBins)
  let useBins = nBins > 1
  if useBins and f.partFvBins.len != nf:
    var fracSum = 0.0
    var normF: array[MaxFlakeSizeBins, float64]
    for k in 0 ..< nBins: fracSum += max(float64(flCfg.bins[k].spallFrac), 0.0)
    if fracSum > 1e-30:
      for k in 0 ..< nBins: normF[k] = max(float64(flCfg.bins[k].spallFrac), 0.0) / fracSum
    else:
      for k in 0 ..< nBins: normF[k] = 1.0 / float64(nBins)
    f.partFvBins.setLen(nf)
    for i in 0 ..< nf:
      let a0 = max(float64(f.partFv[i]), 0.0)
      for k in 0 ..< MaxFlakeSizeBins:
        f.partFvBins[i][k] = if k < nBins: T(a0 * normF[k]) else: T(0)

  let ns = f.staticBoundaryPos.len
  let hasWalls = flCfg.enableRedeposition and ns > 0 and f.staticBoundaryPsi.len == ns and
    ((slabOk and f.scratch.sbSlab.active and f.scratch.sbSlab.counts.len >= nf) or
     ((not slabOk) and f.scratch.sbOff.len == nf + 1))
  if hasWalls and f.sbFoulVol.len != ns:
    let old = f.sbFoulVol.len
    f.sbFoulVol.setLen(ns)
    for b in old ..< ns: f.sbFoulVol[b] = T(0)

  template ensureF64(a: var seq[float64]; n: int) =
    if a.len != n: a.setLen(n)
  ensureF64(f.scratch.flakeVpmX, nf)
  ensureF64(f.scratch.flakeVpmY, nf)
  ensureF64(f.scratch.flakeVpmZ, nf)
  ensureF64(f.scratch.flakeScale, nf)
  ensureF64(f.scratch.flakeWallDepI, nf)
  ensureF64(f.scratch.flakeNewAlpha, nf)

  let gMag = sqrt(float64(gravity.x)*float64(gravity.x) + float64(gravity.y)*float64(gravity.y) + float64(gravity.z)*float64(gravity.z))
  let gHatX = if gMag > 1e-12: float64(gravity.x) / gMag else: 0.0
  let gHatY = if gMag > 1e-12: float64(gravity.y) / gMag else: 0.0
  let gHatZ = if gMag > 1e-12: float64(gravity.z) / gMag else: 0.0

  let isMulti = f.isMultiphase and f.phases.len > 0 and f.phaseId.len == nf and f.pMass.len == nf
  let rhoRef = max(float64(f.cfg.restDensity), 1e-9)
  let muRef = max(float64(f.cfg.rheology.viscosity), 1e-6)
  let hasPred = f.scratch.predX.len == nf and f.scratch.predY.len == nf and f.scratch.predZ.len == nf
  let hasNorm = hasWalls and f.staticBoundaryNormal.len == ns
  let hasTemp = hasWalls and f.staticBoundaryTemp.len == ns
  let hasRheoMu = f.scratch.rheoMuEff.len >= nf
  let freshTau = hasWalls and hasFreshSpallTau and f.scratch.spallWallWsum.len == ns and f.scratch.spallWallTau.len == ns

  var ctx = FlakeSubstepCtx[T](
    nf: nf, ns: if hasWalls: ns else: 0, nBins: nBins,
    dt64: float64(dt), h64: float64(f.kernel.h), gMag: gMag,
    gHatX: gHatX, gHatY: gHatY, gHatZ: gHatZ,
    h2: f.kernel.h2,
    invRho0Ref: T(1.0 / rhoRef),
    mSingle: f.particleMass, rho0Single: f.cfg.restDensity,
    muSingle: f.cfg.rheology.viscosity,
    kernel: f.kernel,
    isMultiphase: isMulti, useSlab: slabOk, hasPred: hasPred, hasNorm: hasNorm,
    hasTemp: hasTemp, hasRheoMu: hasRheoMu, useBins: useBins, hasFreshSpallTau: freshTau,
    flCfg: flCfg,
    pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    vel: cast[ptr UncheckedArray[Vec3[T]]](addr f.vel[0]),
    sbPos: if hasWalls: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
    sbNormal: if hasNorm: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryNormal[0]) else: nil,
    px: if hasPred: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]) else: nil,
    py: if hasPred: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]) else: nil,
    pz: if hasPred: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]) else: nil,
    pMass: if isMulti: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    sbPsi: if hasWalls: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
    sbTemp: if hasTemp: cast[ptr UncheckedArray[T]](addr f.staticBoundaryTemp[0]) else: nil,
    sbFoulVol: if hasWalls: cast[ptr UncheckedArray[T]](addr f.sbFoulVol[0]) else: nil,
    sbBedBins: if hasWalls and f.sbBedVolBins.len == ns: cast[ptr UncheckedArray[array[MaxFlakeSizeBins, T]]](addr f.sbBedVolBins[0]) else: nil,
    rheoMuEff: if hasRheoMu: cast[ptr UncheckedArray[T]](addr f.scratch.rheoMuEff[0]) else: nil,
    partFv: cast[ptr UncheckedArray[T]](addr f.partFv[0]),
    partFvBins: if useBins: cast[ptr UncheckedArray[array[MaxFlakeSizeBins, T]]](addr f.partFvBins[0]) else: nil,
    phaseId: if isMulti: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if isMulti: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    spallWsum: if freshTau: cast[ptr UncheckedArray[float64]](addr f.scratch.spallWallWsum[0]) else: nil,
    spallTau: if freshTau: cast[ptr UncheckedArray[float64]](addr f.scratch.spallWallTau[0]) else: nil,
    vpmX: cast[ptr UncheckedArray[float64]](addr f.scratch.flakeVpmX[0]),
    vpmY: cast[ptr UncheckedArray[float64]](addr f.scratch.flakeVpmY[0]),
    vpmZ: cast[ptr UncheckedArray[float64]](addr f.scratch.flakeVpmZ[0]),
    scale: cast[ptr UncheckedArray[float64]](addr f.scratch.flakeScale[0]),
    wallDepI: cast[ptr UncheckedArray[float64]](addr f.scratch.flakeWallDepI[0]),
    newAlpha: cast[ptr UncheckedArray[float64]](addr f.scratch.flakeNewAlpha[0]),
  )
  if slabOk:
    ctx.ffHasOv = f.scratch.ffSlab.hasOverflow
    ctx.ffMax = f.scratch.ffSlab.maxSlab
    ctx.ffCnt = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0])
    ctx.ffSlab = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0])
    ctx.ffOvOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0])
    ctx.ffOvIdx = if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil
    if hasWalls:
      ctx.sbHasOv = f.scratch.sbSlab.hasOverflow
      ctx.sbMax = f.scratch.sbSlab.maxSlab
      ctx.sbCnt = cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0])
      ctx.sbSlab = cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0])
      ctx.sbOvOff = cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0])
      ctx.sbOvIdx = if f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil
  else:
    ctx.ffOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0])
    ctx.ffIdx = if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil
    if hasWalls:
      ctx.sbOff = cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0])
      ctx.sbIdx = if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil

  for k in 0 ..< nBins:
    let bCfg = flCfg.bins[k]
    let tr = evalFlakeTerminalSpeed(
      flCfg.dragModel, float64(bCfg.diameter), float64(bCfg.density),
      float64(bCfg.sphericity), rhoRef, muRef, gMag
    )
    ctx.binIdx = k
    ctx.vTermInf = tr.vTerm
    ctx.nRz = evalRichardsonZakiExp(tr.reP)
    ctx.rhoP = float64(bCfg.density)
    ctx.dP = float64(bCfg.diameter)

    if poolPtr != nil:
      poolPtr[].parallelFor(nf, 16, flakePass0Worker[T], addr ctx)
      poolPtr[].parallelFor(nf, 16, flakePass1Worker[T], addr ctx)
      poolPtr[].parallelFor(nf, 16, flakePass2aWorker[T], addr ctx)
    else:
      flakePass0Worker[T](0, nf, addr ctx)
      flakePass1Worker[T](0, nf, addr ctx)
      flakePass2aWorker[T](0, nf, addr ctx)

    if useBins:
      for i in 0 ..< nf:
        f.partFvBins[i][k] = T(ctx.newAlpha[i])
    else:
      for i in 0 ..< nf:
        f.partFv[i] = T(ctx.newAlpha[i])

    # Pass 2b: deterministic canonical serial scatter into f.sbFoulVol[b]
    if hasWalls:
      for i in 0 ..< nf:
        let dW = ctx.wallDepI[i]
        if dW <= 0.0: continue
        var wSum = 0.0
        template accWs(bIdx: int32) =
          wSum += flakeWallKernelW(addr ctx, i, int(bIdx))
        if slabOk:
          let cnt = int(ctx.sbCnt[i]); let base = i * int(ctx.sbMax); let lim = min(cnt, int(ctx.sbMax))
          for m in 0 ..< lim: accWs(ctx.sbSlab[base + m])
          if ctx.sbHasOv and cnt > int(ctx.sbMax):
            for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): accWs(ctx.sbOvIdx[e])
        else:
          for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): accWs(ctx.sbIdx[e])
        if wSum <= 1e-30: continue
        let rho0i =
          if isMulti: max(float64(ctx.phases[int(ctx.phaseId[i])].restDensity), 1e-9)
          else: rhoRef
        let muFallback =
          if isMulti: max(float64(ctx.phases[int(ctx.phaseId[i])].rheology.viscosity), 1e-9)
          else: muRef
        let muI =
          if hasRheoMu and float64(ctx.rheoMuEff[i]) > 0.0: float64(ctx.rheoMuEff[i])
          else: muFallback
        var depSum = 0.0
        template accDep(bIdx: int32) =
          let b = int(bIdx)
          let w = flakeWallKernelW(addr ctx, i, b)
          if w > 0.0:
            let nrm = flakeWallNormal(addr ctx, i, b)
            let vn = -(ctx.vpmX[i] * nrm.nx + ctx.vpmY[i] * nrm.ny + ctx.vpmZ[i] * nrm.nz)
            let tauW = flakeLocalWallShear(addr ctx, i, b)
            let vTurb = float64(flCfg.kTurbDep) * evalWoodTurbImpactionVel(ctx.rhoP, ctx.dP, rho0i, muI, tauW)
            let vDep = max(vn, 0.0) + vTurb
            let tW = if hasTemp: float64(ctx.sbTemp[b]) else: float64(flCfg.tWallStickRef)
            let pStick = evalFlakeWallStickingProb(flCfg, tauW, tW)
            let vb = max(float64(ctx.sbPsi[b]) * float64(ctx.invRho0Ref), 1e-18)
            let aPatch = pow(vb, 2.0 / 3.0)
            depSum += (w / wSum) * aPatch * vDep * pStick
        if slabOk:
          let cnt = int(ctx.sbCnt[i]); let base = i * int(ctx.sbMax); let lim = min(cnt, int(ctx.sbMax))
          for m in 0 ..< lim: accDep(ctx.sbSlab[base + m])
          if ctx.sbHasOv and cnt > int(ctx.sbMax):
            for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): accDep(ctx.sbOvIdx[e])
        else:
          for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): accDep(ctx.sbIdx[e])
        if depSum <= 1e-30: continue
        template scatterW(bIdx: int32) =
          let b = int(bIdx)
          let w = flakeWallKernelW(addr ctx, i, b)
          if w > 0.0:
            let nrm = flakeWallNormal(addr ctx, i, b)
            let vn = -(ctx.vpmX[i] * nrm.nx + ctx.vpmY[i] * nrm.ny + ctx.vpmZ[i] * nrm.nz)
            let tauW = flakeLocalWallShear(addr ctx, i, b)
            let vTurb = float64(flCfg.kTurbDep) * evalWoodTurbImpactionVel(ctx.rhoP, ctx.dP, rho0i, muI, tauW)
            let vDep = max(vn, 0.0) + vTurb
            let tW = if hasTemp: float64(ctx.sbTemp[b]) else: float64(flCfg.tWallStickRef)
            let pStick = evalFlakeWallStickingProb(flCfg, tauW, tW)
            let vb = max(float64(ctx.sbPsi[b]) * float64(ctx.invRho0Ref), 1e-18)
            let aPatch = pow(vb, 2.0 / 3.0)
            let contrib = (w / wSum) * aPatch * vDep * pStick
            ctx.sbFoulVol[b] = T(float64(ctx.sbFoulVol[b]) + dW * (contrib / depSum))
            if ctx.sbBedBins != nil:
              ctx.sbBedBins[b][k] = T(float64(ctx.sbBedBins[b][k]) + dW * (contrib / depSum))
        if slabOk:
          let cnt = int(ctx.sbCnt[i]); let base = i * int(ctx.sbMax); let lim = min(cnt, int(ctx.sbMax))
          for m in 0 ..< lim: scatterW(ctx.sbSlab[base + m])
          if ctx.sbHasOv and cnt > int(ctx.sbMax):
            for e in int(ctx.sbOvOff[i]) ..< int(ctx.sbOvOff[i + 1]): scatterW(ctx.sbOvIdx[e])
        else:
          for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]): scatterW(ctx.sbIdx[e])

  if useBins:
    for i in 0 ..< nf:
      var sTot = 0.0
      for k in 0 ..< nBins: sTot += float64(f.partFvBins[i][k])
      f.partFv[i] = T(sTot)


# =============================================================================
# Slice 38: Flake Population Balance (MPRK22) & Shields Bed-Load Resuspension
# =============================================================================

const Slice38PbeTurbFloorG = 25.0 ## sub-grid turbulence shear-rate floor G_turb [1/s]

proc hasActiveFlakePbe*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].flakePbe.enabled: return true
  f.cfg.flakePbe.enabled

proc hasActiveBedResuspension*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].bedResuspension.enabled: return true
  f.cfg.bedResuspension.enabled

proc activeFlakeTransportCfg[T: SomeFloat](f: PbfFluidSystem[T]): FlakeTransportDef[T] =
  result = f.cfg.flakeTransport
  if not result.enabled and f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].flakeTransport.enabled:
        return f.phases[p].flakeTransport

proc activeFlakePbeCfg[T: SomeFloat](f: PbfFluidSystem[T]): FlakePbeDef[T] =
  result = f.cfg.flakePbe
  if not result.enabled and f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].flakePbe.enabled:
        return f.phases[p].flakePbe

proc activeBedResuspensionCfg[T: SomeFloat](f: PbfFluidSystem[T]): BedResuspensionDef[T] =
  result = f.cfg.bedResuspension
  if not result.enabled and f.isMultiphase and f.phases.len > 0:
    for p in 0 ..< f.phases.len:
      if f.phases[p].bedResuspension.enabled:
        return f.phases[p].bedResuspension

proc flakeBinFractions[T: SomeFloat](flCfg: FlakeTransportDef[T]; nBins: int): array[MaxFlakeSizeBins, float64] =
  var fracSum = 0.0
  for k in 0 ..< nBins: fracSum += max(float64(flCfg.bins[k].spallFrac), 0.0)
  for k in 0 ..< nBins:
    result[k] =
      if fracSum > 1e-30: max(float64(flCfg.bins[k].spallFrac), 0.0) / fracSum
      else: 1.0 / float64(nBins)

proc ensureBedVolBins[T: SomeFloat](f: var PbfFluidSystem[T]; flCfg: FlakeTransportDef[T]; nBins: int) =
  ## Trap 2: lazily seeds sbBedVolBins from the existing total sbFoulVol (distributed by
  ## normalized spallFrac). When already allocated, reconciles the per-bin bed with
  ## sbFoulVol if other processes (spallation, burn-off, thermophoresis) changed the total.
  let ns = f.staticBoundaryPos.len
  let frac = flakeBinFractions(flCfg, nBins)
  if f.sbFoulVol.len != ns:
    let old = f.sbFoulVol.len
    f.sbFoulVol.setLen(ns)
    for b in old ..< ns: f.sbFoulVol[b] = T(0)
  if f.sbBedVolBins.len != ns:
    let old = f.sbBedVolBins.len
    f.sbBedVolBins.setLen(ns)
    for b in 0 ..< ns:
      if b < old:
        continue
      let v0 = max(float64(f.sbFoulVol[b]), 0.0)
      for k in 0 ..< MaxFlakeSizeBins:
        f.sbBedVolBins[b][k] = if k < nBins: T(v0 * frac[k]) else: T(0)
  for b in 0 ..< ns:
    let foul = max(float64(f.sbFoulVol[b]), 0.0)
    var sumB = 0.0
    for k in 0 ..< nBins: sumB += max(float64(f.sbBedVolBins[b][k]), 0.0)
    let tol = 1e-12 * max(foul, sumB)
    if abs(sumB - foul) <= tol: continue
    if sumB > 1e-30:
      let sc = foul / sumB
      for k in 0 ..< nBins:
        f.sbBedVolBins[b][k] = T(max(float64(f.sbBedVolBins[b][k]), 0.0) * sc)
    else:
      for k in 0 ..< nBins:
        f.sbBedVolBins[b][k] = T(foul * frac[k])

type
  PbeSubstepCtx[T: SomeFloat] = object
    nf: int
    nBins: int
    dt64: float64
    h2: T
    rhoRef: float64
    muRef: float64
    tempRef: float64
    gMag: float64
    mSingle: float64
    hasRheoGdot: bool
    hasTemp: bool
    useSlab, ffHasOv: bool
    ffMax: int
    pbeCfg: FlakePbeDef[T]
    flCfg: FlakeTransportDef[T]
    kernel: FluidKernel[T]
    pos: ptr UncheckedArray[Vec3[T]]
    vel: ptr UncheckedArray[Vec3[T]]
    temp: ptr UncheckedArray[T]
    rheoGdot: ptr UncheckedArray[T]
    partFvBins: ptr UncheckedArray[array[MaxFlakeSizeBins, T]]
    pbeNewBins: ptr UncheckedArray[array[MaxFlakeSizeBins, T]]
    ffCnt: ptr UncheckedArray[int32]
    ffSlab: ptr UncheckedArray[int32]
    ffOvOff: ptr UncheckedArray[int32]
    ffOvIdx: ptr UncheckedArray[int32]
    ffOff: ptr UncheckedArray[int32]
    ffIdx: ptr UncheckedArray[int32]

proc pbeLocalSphStrainRate[T: SomeFloat](c: ptr PbeSubstepCtx[T]; i: int): float64 {.inline.} =
  ## Trap 1: reuse rheoGdot only when rheology populated it; otherwise compute the local
  ## SPH velocity-gradient strain rate G = sqrt(2 D:D) inline.
  if c.hasRheoGdot:
    return max(float64(c.rheoGdot[i]), 0.0)
  let pi = c.pos[i]
  let vi = c.vel[i]
  let volJ = c.mSingle / max(c.rhoRef, 1e-9)
  var gxx, gxy, gxz, gyx, gyy, gyz, gzx, gzy, gzz = 0.0
  template accumJ(j: int) =
    if j != i:
      let rij = pi - c.pos[j]
      let r2 = lengthSq(rij)
      if r2 > T(1e-24) and r2 < c.h2:
        let r = sqrt(r2)
        let gw = evalGradW(c.kernel, rij, r)
        let dv = c.vel[j] - vi
        let wx = float64(gw.x) * volJ
        let wy = float64(gw.y) * volJ
        let wz = float64(gw.z) * volJ
        gxx += float64(dv.x) * wx; gxy += float64(dv.x) * wy; gxz += float64(dv.x) * wz
        gyx += float64(dv.y) * wx; gyy += float64(dv.y) * wy; gyz += float64(dv.y) * wz
        gzx += float64(dv.z) * wx; gzy += float64(dv.z) * wy; gzz += float64(dv.z) * wz
  if c.useSlab:
    let cnt = int(c.ffCnt[i])
    let base = i * c.ffMax
    for k in 0 ..< min(cnt, c.ffMax):
      accumJ(int(c.ffSlab[base + k]))
    if c.ffHasOv and cnt > c.ffMax:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]):
        accumJ(int(c.ffOvIdx[e]))
  else:
    for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      accumJ(int(c.ffIdx[e]))
  let dxy = 0.5 * (gxy + gyx)
  let dxz = 0.5 * (gxz + gzx)
  let dyz = 0.5 * (gyz + gzy)
  sqrt(max(2.0 * (gxx*gxx + gyy*gyy + gzz*gzz + 2.0*(dxy*dxy + dxz*dxz + dyz*dyz)), 0.0))

proc pbeWorkerRange[T: SomeFloat](lo, hi: int; raw: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbeSubstepCtx[T]](raw)
  var dEff: array[MaxFlakeSizeBins, float64]
  var vols: array[MaxFlakeSizeBins, float64]
  var vt: array[MaxFlakeSizeBins, float64]
  let d0 = max(float64(c.flCfg.bins[0].diameter), 1e-12)
  let df = float64(c.pbeCfg.fractalDim)
  for k in 0 ..< c.nBins:
    let dk = max(float64(c.flCfg.bins[k].diameter), 1e-12)
    dEff[k] = evalEffectiveDiameter(dk, d0, df)
    vols[k] = (PI / 6.0) * dk * dk * dk
    let tr = evalFlakeTerminalSpeed(
      c.flCfg.dragModel, dk, float64(c.flCfg.bins[k].density),
      float64(c.flCfg.bins[k].sphericity), c.rhoRef, c.muRef, c.gMag
    )
    vt[k] = tr.vTerm

  for i in lo ..< hi:
    var aIn: array[MaxFlakeSizeBins, float64]
    var aTot = 0.0
    for k in 0 ..< c.nBins:
      aIn[k] = max(float64(c.partFvBins[i][k]), 0.0)
      aTot += aIn[k]
    if aTot <= 1e-30:
      for k in 0 ..< MaxFlakeSizeBins: c.pbeNewBins[i][k] = T(0)
      continue
    let gSph = pbeLocalSphStrainRate(c, i)
    let gEff = sqrt(gSph * gSph + Slice38PbeTurbFloorG * Slice38PbeTurbFloorG)
    let tempI = if c.hasTemp: max(float64(c.temp[i]), 200.0) else: c.tempRef
    var beta: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
    var sRate: array[MaxFlakeSizeBins, float64]
    for a in 0 ..< c.nBins:
      sRate[a] = evalBreakupRate(c.pbeCfg, a, dEff[a], dEff[0], gEff)
      for b in a ..< c.nBins:
        let bij = evalCoagKernel(c.pbeCfg, dEff[a], dEff[b], vt[a], vt[b], gEff, tempI, c.muRef)
        beta[a][b] = bij
        beta[b][a] = bij
    let aOut = stepFlakePbe(c.pbeCfg, c.nBins, c.dt64, vols, beta, sRate, aIn)
    for k in 0 ..< MaxFlakeSizeBins:
      c.pbeNewBins[i][k] = if k < c.nBins: T(aOut[k]) else: T(0)

proc applyFlakePbeSubstep*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  dt: T;
  useSlab: bool;
  poolPtr: ptr ForkJoinPool = nil;
) =
  ## Slice 38: per-particle parallel Kumar-Ramkrishna fixed-pivot population balance
  ## (Smoluchowski/Saffman-Turner coagulation, differential settling, shear breakup)
  ## integrated with unconditionally positive MPE / MPRK22 Patankar schemes.
  ## Early-returns for nBins < 2 (Trap 5). Writes disjoint per-particle outputs, so
  ## results are bit-exact for S == T1 == T4 == T8.
  let nf = f.pos.len
  if nf == 0 or dt <= T(0) or not f.hasActiveFlakePbe() or not f.hasActiveFlakeTransport():
    return
  let pbeCfg = f.activeFlakePbeCfg()
  if not pbeCfg.enabled: return
  let flCfg = f.activeFlakeTransportCfg()
  if not flCfg.enabled: return
  let nBins = clamp(flCfg.nBins, 1, MaxFlakeSizeBins)
  if nBins < 2: return
  if f.partFv.len != nf: return
  if f.partFvBins.len != nf:
    let frac = flakeBinFractions(flCfg, nBins)
    f.partFvBins.setLen(nf)
    for i in 0 ..< nf:
      let a0 = max(float64(f.partFv[i]), 0.0)
      for k in 0 ..< MaxFlakeSizeBins:
        f.partFvBins[i][k] = if k < nBins: T(a0 * frac[k]) else: T(0)
  let slabOk = f.scratch.ffSlab.active and f.scratch.ffSlab.counts.len >= nf and
    (useSlab or f.scratch.ffIdx.len == 0)
  let csrOk = (not slabOk) and f.scratch.ffOff.len == nf + 1 and f.scratch.ffIdx.len > 0
  if not slabOk and not csrOk:
    return
  if f.scratch.pbeNewBins.len != nf:
    f.scratch.pbeNewBins.setLen(nf)
  let gMag = float64(length(f.cfg.gravity))
  var ctx = PbeSubstepCtx[T](
    nf: nf, nBins: nBins, dt64: float64(dt), h2: f.kernel.h2,
    rhoRef: max(float64(f.cfg.restDensity), 1e-9),
    muRef: max(float64(f.cfg.rheology.viscosity), 1e-6),
    tempRef: 300.0, gMag: gMag,
    mSingle: float64(f.particleMass),
    hasRheoGdot: f.cfg.rheology.kind != rkNone and f.scratch.rheoGdot.len >= nf,
    hasTemp: f.temp.len == nf,
    useSlab: slabOk,
    pbeCfg: pbeCfg, flCfg: flCfg, kernel: f.kernel,
    pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    vel: cast[ptr UncheckedArray[Vec3[T]]](addr f.vel[0]),
    temp: if f.temp.len == nf: cast[ptr UncheckedArray[T]](addr f.temp[0]) else: nil,
    rheoGdot: if f.scratch.rheoGdot.len >= nf: cast[ptr UncheckedArray[T]](addr f.scratch.rheoGdot[0]) else: nil,
    partFvBins: cast[ptr UncheckedArray[array[MaxFlakeSizeBins, T]]](addr f.partFvBins[0]),
    pbeNewBins: cast[ptr UncheckedArray[array[MaxFlakeSizeBins, T]]](addr f.scratch.pbeNewBins[0]),
  )
  if slabOk:
    ctx.ffHasOv = f.scratch.ffSlab.hasOverflow
    ctx.ffMax = int(f.scratch.ffSlab.maxSlab)
    ctx.ffCnt = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0])
    ctx.ffSlab = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0])
    ctx.ffOvOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0])
    ctx.ffOvIdx = if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil
  else:
    ctx.ffOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0])
    ctx.ffIdx = if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil

  if poolPtr != nil:
    poolPtr[].parallelFor(nf, 16, pbeWorkerRange[T], addr ctx)
  else:
    pbeWorkerRange[T](0, nf, addr ctx)

  for i in 0 ..< nf:
    var sumA = 0.0
    for k in 0 ..< nBins:
      f.partFvBins[i][k] = f.scratch.pbeNewBins[i][k]
      sumA += float64(f.scratch.pbeNewBins[i][k])
    f.partFv[i] = T(sumA)

proc applyShieldsBedResuspensionSubstep*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  dt: T;
  useSlab: bool;
  hasFreshSpallTau: bool = false;
  tauWallImposed: float64 = -1.0;
) =
  ## Slice 38: deterministic 2-pass packing-headroom-limited Shields bed-load
  ## resuspension (Soulsby-Whitehouse threshold; van Rijn or Partheniades pickup)
  ## with exact solid-volume conservation between sbBedVolBins / sbFoulVol and
  ## fluid partFvBins / partFv, in canonical fluid order (S == T1 == T4 == T8).
  ## Wall shear tau_w per boundary patch: fresh spallation wall shear if available,
  ## otherwise kernel-weighted mu*|v_t|/y_n (+ optional imposed override >= 0).
  let nf = f.pos.len
  let ns = f.staticBoundaryPos.len
  if nf == 0 or ns == 0 or dt <= T(0) or not f.hasActiveBedResuspension() or not f.hasActiveFlakeTransport():
    return
  let bedCfg = f.activeBedResuspensionCfg()
  if not bedCfg.enabled: return
  let flCfg = f.activeFlakeTransportCfg()
  if not flCfg.enabled: return
  if f.partFv.len != nf or f.staticBoundaryPsi.len != ns:
    return
  # Prefer the slab lists when they are populated (prepareFluidNeighbors builds slab
  # lists only); otherwise use the CSR lists built by the CSR substep path.
  let slabOk = f.scratch.sbSlab.active and f.scratch.sbSlab.counts.len >= nf and
    (useSlab or f.scratch.sbIdx.len == 0)
  let csrOk = (not slabOk) and f.scratch.sbOff.len == nf + 1 and f.scratch.sbIdx.len > 0
  if not slabOk and not csrOk:
    return
  let nBins = clamp(flCfg.nBins, 1, MaxFlakeSizeBins)
  let useBins = nBins > 1
  if useBins and f.partFvBins.len != nf:
    let frac = flakeBinFractions(flCfg, nBins)
    f.partFvBins.setLen(nf)
    for i in 0 ..< nf:
      let a0 = max(float64(f.partFv[i]), 0.0)
      for k in 0 ..< MaxFlakeSizeBins:
        f.partFvBins[i][k] = if k < nBins: T(a0 * frac[k]) else: T(0)
  f.ensureBedVolBins(flCfg, nBins)

  template ensureLen[E](a: var seq[E]; n: int) =
    if a.len != n: a.setLen(n)
  ensureLen(f.scratch.bedReqBins, ns)
  ensureLen(f.scratch.bedFluidWsum, ns)
  ensureLen(f.scratch.bedFluidTauWsum, ns)
  ensureLen(f.scratch.bedFluidReqSum, nf)
  ensureLen(f.scratch.bedFluidScale, nf)
  for b in 0 ..< ns:
    f.scratch.bedFluidWsum[b] = 0.0
    f.scratch.bedFluidTauWsum[b] = 0.0
    for k in 0 ..< MaxFlakeSizeBins: f.scratch.bedReqBins[b][k] = 0.0
  for i in 0 ..< nf:
    f.scratch.bedFluidReqSum[i] = 0.0
    f.scratch.bedFluidScale[i] = 1.0

  let rhoF = max(float64(f.cfg.restDensity), 1e-9)
  let muF = max(float64(f.cfg.rheology.viscosity), 1e-6)
  let gMag = float64(length(f.cfg.gravity))
  let gHat = if gMag > 1e-12: vec3(f.cfg.gravity.x / T(gMag), f.cfg.gravity.y / T(gMag), f.cfg.gravity.z / T(gMag)) else: vec3(T(0), T(-1), T(0))
  let volFluidI = float64(f.particleMass) / rhoF
  let alphaPack = if float64(flCfg.alphaPack) > 0.0: float64(flCfg.alphaPack) else: 0.64
  let h2 = f.kernel.h2
  let h64 = float64(f.kernel.h)
  let hasNorm = f.staticBoundaryNormal.len == ns
  let freshTau = hasFreshSpallTau and f.scratch.spallWallWsum.len == ns and f.scratch.spallWallTau.len == ns
  let sbHasOv = slabOk and f.scratch.sbSlab.hasOverflow
  let sbMax = if slabOk: int(f.scratch.sbSlab.maxSlab) else: 0

  template forEachSb(i: int; body: untyped) =
    if slabOk:
      let cnt = int(f.scratch.sbSlab.counts[i])
      let base = i * sbMax
      for kk in 0 ..< min(cnt, sbMax):
        let sbB {.inject.} = int(f.scratch.sbSlab.slab[base + kk])
        body
      if sbHasOv and cnt > sbMax:
        for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]):
          let sbB {.inject.} = int(f.scratch.sbSlab.ovIdx[e])
          body
    else:
      for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
        let sbB {.inject.} = int(f.scratch.sbIdx[e])
        body

  # Pass 1a: kernel weights and kernel-weighted wall shear per boundary patch
  for i in 0 ..< nf:
    let pi = f.pos[i]
    forEachSb(i):
      let d = pi - f.staticBoundaryPos[sbB]
      let r2 = lengthSq(d)
      if r2 < h2:
        let w = float64(evalW(f.kernel, sqrt(r2)))
        if w > 0.0:
          f.scratch.bedFluidWsum[sbB] += w
          if tauWallImposed < 0.0 and not freshTau:
            var nx = 0.0; var ny = 0.0; var nz = 0.0
            if hasNorm:
              let nb = f.staticBoundaryNormal[sbB]
              let nL = sqrt(float64(nb.x)*float64(nb.x) + float64(nb.y)*float64(nb.y) + float64(nb.z)*float64(nb.z))
              if nL > 1e-6:
                nx = float64(nb.x) / nL; ny = float64(nb.y) / nL; nz = float64(nb.z) / nL
            let dx = -float64(d.x); let dy = -float64(d.y); let dz = -float64(d.z)
            let dist = sqrt(dx*dx + dy*dy + dz*dz)
            if nx == 0.0 and ny == 0.0 and nz == 0.0 and dist > 1e-12:
              nx = dx / dist; ny = dy / dist; nz = dz / dist
            let yn = max(abs(dx * nx + dy * ny + dz * nz), 0.1 * h64)
            let v = f.vel[i]
            let vn = float64(v.x) * nx + float64(v.y) * ny + float64(v.z) * nz
            let vtx = float64(v.x) - vn * nx
            let vty = float64(v.y) - vn * ny
            let vtz = float64(v.z) - vn * nz
            let vt = sqrt(vtx*vtx + vty*vty + vtz*vtz)
            f.scratch.bedFluidTauWsum[sbB] += w * muF * vt / yn

  # Pass 1b: per-boundary per-bin requested pickup volume
  for sbB in 0 ..< ns:
    if f.scratch.bedFluidWsum[sbB] <= 1e-30: continue
    var bTot = 0.0
    for k in 0 ..< nBins: bTot += max(float64(f.sbBedVolBins[sbB][k]), 0.0)
    if bTot <= 1e-30: continue
    let tauW =
      if tauWallImposed >= 0.0: tauWallImposed
      elif freshTau:
        if f.scratch.spallWallWsum[sbB] > 1e-30: max(f.scratch.spallWallTau[sbB] / f.scratch.spallWallWsum[sbB], 0.0) else: 0.0
      else: f.scratch.bedFluidTauWsum[sbB] / f.scratch.bedFluidWsum[sbB]
    if tauW <= 0.0: continue
    let aPatch = pow(max(float64(f.staticBoundaryPsi[sbB]) / rhoF, 1e-18), 2.0 / 3.0)
    let cosBeta =
      if hasNorm: -float64(dot(f.staticBoundaryNormal[sbB], gHat))
      else: 1.0
    for k in 0 ..< nBins:
      let vb = max(float64(f.sbBedVolBins[sbB][k]), 0.0)
      if vb <= 0.0: continue
      let eK = evalBedResuspensionFlux(
        bedCfg, float64(flCfg.bins[k].diameter), float64(flCfg.bins[k].density),
        rhoF, muF, gMag, tauW, vb / bTot, cosBeta
      )
      f.scratch.bedReqBins[sbB][k] = min(vb, eK * aPatch * float64(dt))

  # Pass 1c: fluid particle requested incoming solid volume & packing headroom scale
  for i in 0 ..< nf:
    let pi = f.pos[i]
    forEachSb(i):
      let ws = f.scratch.bedFluidWsum[sbB]
      if ws > 1e-30:
        let r2 = lengthSq(pi - f.staticBoundaryPos[sbB])
        if r2 < h2:
          let frac = float64(evalW(f.kernel, sqrt(r2))) / ws
          var reqB = 0.0
          for k in 0 ..< nBins: reqB += f.scratch.bedReqBins[sbB][k]
          f.scratch.bedFluidReqSum[i] += frac * reqB
  for i in 0 ..< nf:
    let headroom = max(0.0, (alphaPack - max(float64(f.partFv[i]), 0.0)) * volFluidI)
    if f.scratch.bedFluidReqSum[i] > headroom and f.scratch.bedFluidReqSum[i] > 1e-30:
      f.scratch.bedFluidScale[i] = headroom / f.scratch.bedFluidReqSum[i]
    else:
      f.scratch.bedFluidScale[i] = 1.0

  # Pass 2: exact conservative bed -> fluid transfer in canonical fluid order
  for i in 0 ..< nf:
    let pi = f.pos[i]
    let scI = f.scratch.bedFluidScale[i]
    forEachSb(i):
      let ws = f.scratch.bedFluidWsum[sbB]
      if ws > 1e-30:
        let r2 = lengthSq(pi - f.staticBoundaryPos[sbB])
        if r2 < h2:
          let frac = (float64(evalW(f.kernel, sqrt(r2))) / ws) * scI
          var dvTot = 0.0
          for k in 0 ..< nBins:
            let dv = min(f.scratch.bedReqBins[sbB][k] * frac, max(float64(f.sbBedVolBins[sbB][k]), 0.0))
            if dv > 0.0:
              f.sbBedVolBins[sbB][k] = T(max(0.0, float64(f.sbBedVolBins[sbB][k]) - dv))
              if useBins:
                f.partFvBins[i][k] = T(float64(f.partFvBins[i][k]) + dv / volFluidI)
              dvTot += dv
          if dvTot > 0.0:
            f.sbFoulVol[sbB] = T(max(0.0, float64(f.sbFoulVol[sbB]) - dvTot))
            f.partFv[i] = T(float64(f.partFv[i]) + dvTot / volFluidI)

type
  BjerknesSubstepCtx[T: SomeFloat] = object
    nf: int
    dt, vol0: T
    isMultiphase, useSlab, ffHasOv, hasLam: bool
    ffMax: int32
    singleBj: BjerknesDef[T]
    singleCav: CavitationDef[T]
    pos, vel: ptr UncheckedArray[Vec3[T]]
    lam, bubbleR, vDot, sMean: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    fOut: ptr UncheckedArray[Vec3[T]]
    dpRadOut: ptr UncheckedArray[T]

proc bjerknesSubstepWorker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr BjerknesSubstepCtx[T]](user)
  for i in startI ..< endI:
    let bj = if c.isMultiphase: c.phases[int(c.phaseId[i])].bjerknes else: c.singleBj
    if not bj.enabled:
      c.fOut[i] = zeroVec3[T]()
      c.dpRadOut[i] = T(0)
      continue
    let rCut = float64(bj.rCutoff)
    let beta = clamp(float64(bj.betaRadMax), 0.0, 1.0)
    let pi = c.pos[i]; let ri = c.bubbleR[i]; let vi = c.vDot[i]
    var fx = 0.0; var fy = 0.0; var fz = 0.0
    var dpSum = 0.0
    template accNb(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let f = evalSecondaryBjerknesTransientPair(bj, pi, c.pos[j], ri, c.bubbleR[j], vi, c.vDot[j])
        fx += float64(f.x); fy += float64(f.y); fz += float64(f.z)
        if bj.radialCoupling:
          let dx = float64(c.pos[j].x) - float64(pi.x)
          let dy = float64(c.pos[j].y) - float64(pi.y)
          let dz = float64(c.pos[j].z) - float64(pi.z)
          let d2 = dx * dx + dy * dy + dz * dz
          if rCut <= 0.0 or d2 <= rCut * rCut:
            let soft = max(float64(bj.cSoft) * (float64(ri) + float64(c.bubbleR[j])), float64(bj.dMin))
            let dEff = sqrt(d2 + soft * soft)
            dpSum += float64(c.sMean[j]) / dEff
    if c.useSlab:
      let cnt = int(c.ffCnt[i]); let base = i * int(c.ffMax); let lim = min(cnt, int(c.ffMax))
      for k in 0 ..< lim: accNb(c.ffSlab[base + k])
      if c.ffHasOv and cnt > int(c.ffMax):
        for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accNb(c.ffOvIdx[e])
    else:
      for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]): accNb(c.ffIdx[e])
    c.fOut[i] = vec3(T(fx), T(fy), T(fz))
    let cav = if c.isMultiphase: c.phases[int(c.phaseId[i])].cavitation else: c.singleCav
    let lamI = if c.hasLam: c.lam[i] else: T(0)
    let pLoc = evalLocalFluidPressure(cav, lamI, c.vol0, c.dt, c.vel[i], zeroVec3[T]())
    let lim = beta * max(float64(pLoc), 0.0)
    c.dpRadOut[i] = T(clamp(dpSum, -lim, lim))

proc applySecondaryBjerknesSubstep*[T: SomeFloat](
  f: var PbfFluidSystem[T]; dt: T; useSlab: bool; poolPtr: ptr ForkJoinPool = nil
) =
  ## Slice 35: Read-only parallel gather over Morton-sorted ffSlab/ffOff neighbors
  ## computing momentum-conserving Secondary Bjerknes translational impulses &
  ## beta_rad-clamped radial acoustic pressure focusing dpRad fed into cavitation.
  let nf = f.pos.len
  if nf <= 1 or dt <= T(0) or not f.hasActiveBjerknes() or f.bubbleR.len != nf:
    return
  f.ensureSlice35BjerknesState()
  let slabOk = useSlab and f.scratch.ffSlab.active and f.scratch.ffSlab.counts.len >= nf
  let csrOk = (not slabOk) and f.scratch.ffOff.len == nf + 1
  if not slabOk and not csrOk:
    return
  if f.scratch.bjForceBuf.len != nf: f.scratch.bjForceBuf.setLen(nf)
  if f.scratch.bjDpRadBuf.len != nf: f.scratch.bjDpRadBuf.setLen(nf)
  let isMulti = f.isMultiphase and f.pMass.len == nf and f.phaseId.len == nf and f.phases.len > 0
  let sp = f.cfg.particleSpacing
  var ctx = BjerknesSubstepCtx[T](
    nf: nf, dt: dt, vol0: sp * sp * sp,
    isMultiphase: isMulti, useSlab: slabOk, hasLam: f.scratch.lam.len >= nf,
    singleBj: f.cfg.bjerknes, singleCav: f.cfg.cavitation,
    pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    vel: cast[ptr UncheckedArray[Vec3[T]]](addr f.vel[0]),
    lam: if f.scratch.lam.len >= nf: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]) else: nil,
    bubbleR: cast[ptr UncheckedArray[T]](addr f.bubbleR[0]),
    vDot: cast[ptr UncheckedArray[T]](addr f.cavVdotMean[0]),
    sMean: cast[ptr UncheckedArray[T]](addr f.cavSMeanPrev[0]),
    phaseId: if isMulti: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if isMulti: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    fOut: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.bjForceBuf[0]),
    dpRadOut: cast[ptr UncheckedArray[T]](addr f.scratch.bjDpRadBuf[0]),
  )
  if slabOk:
    ctx.ffHasOv = f.scratch.ffSlab.hasOverflow
    ctx.ffMax = f.scratch.ffSlab.maxSlab
    ctx.ffCnt = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0])
    ctx.ffSlab = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0])
    ctx.ffOvOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0])
    ctx.ffOvIdx = if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil
  else:
    ctx.ffOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0])
    ctx.ffIdx = if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil
  if poolPtr != nil:
    poolPtr[].parallelFor(nf, 32, bjerknesSubstepWorker[T], addr ctx)
  else:
    bjerknesSubstepWorker[T](0, nf, addr ctx)
  let syncVelSoa = slabOk and f.scratch.velX.len >= nf
  for i in 0 ..< nf:
    let mi = if isMulti: f.pMass[i] else: f.particleMass
    let invM = dt / max(mi, T(1e-30))
    let dv = f.scratch.bjForceBuf[i] * invM
    f.vel[i] = f.vel[i] + dv
    if syncVelSoa:
      f.scratch.velX[i] = f.vel[i].x
      f.scratch.velY[i] = f.vel[i].y
      f.scratch.velZ[i] = f.vel[i].z

proc stepSubstepSlab[T: SomeFloat](
  f: var PbfFluidSystem[T];
  subDt: T;
  poolPtr: ptr ForkJoinPool;
) =
  let nf = f.pos.len
  let nIter = max(1, f.cfg.iterations)
  let invSubDt = T(1) / subDt
  let alphaTilde = f.cfg.compliance / (subDt * subDt)
  let normEps = when T is float32: T(1e-6) else: T(1e-12)
  let hasStatic = f.staticBoundaryPos.len > 0

  let useBouss = f.hasActiveBoussinesq()
  let useThermExp = f.hasActiveThermalExpansion()
  let useMar = f.hasActiveMarangoni()
  let useInt = f.hasActiveInterfacialTension()
  let useSurfBc = f.hasActiveThermalSurfaceBc()
  let useWet = f.hasActiveWetting()
  let useVaporPlume = f.hasActiveVaporPlume()
  if (useBouss or useThermExp or useMar or useInt or f.hasActiveThermal()) and f.temp.len != nf:
    let tDef = if f.isMultiphase and f.phases.len > 0: f.phases[0].thermal.tRef else: f.cfg.thermal.tRef
    f.initThermalState(tDef)
  if useVaporPlume and f.vaporFrac.len != nf:
    f.vaporFrac.setLen(nf)
  let gMagPlume = if useVaporPlume: length(f.cfg.gravity) else: T(0)

  # 1. Symplectic velocity prediction & SoA position prediction (+ opt-in Boussinesq & vapor-plume buoyancy/drag)
  if f.cfg.enableDomainClamp:
    let dMin = f.cfg.domainMin
    let dMax = f.cfg.domainMax
    for i in 0 ..< nf:
      var acc = f.cfg.gravity
      if useBouss:
        let bDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].buoyancy else: f.cfg.buoyancy
        acc = acc + evalBoussinesqAccel(bDef, f.temp[i], f.cfg.gravity)
      if useVaporPlume:
        let vp = if f.isMultiphase: f.phases[int(f.phaseId[i])].vaporPlume else: f.cfg.vaporPlume
        let fv = f.vaporFrac[i]
        acc = acc + evalVaporBuoyancyAccel(vp, fv, f.cfg.gravity)
        let vStar = f.vel[i] + acc * subDt
        let damp = evalSemiImplicitDragFactor(vp, fv, length(f.vel[i]), gMagPlume, subDt)
        f.vel[i] = vStar * damp
      else:
        f.vel[i] = f.vel[i] + acc * subDt
      let p = f.pos[i] + f.vel[i] * subDt
      f.scratch.predX[i] = clamp(p.x, dMin.x, dMax.x)
      f.scratch.predY[i] = clamp(p.y, dMin.y, dMax.y)
      f.scratch.predZ[i] = clamp(p.z, dMin.z, dMax.z)
  else:
    for i in 0 ..< nf:
      var acc = f.cfg.gravity
      if useBouss:
        let bDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].buoyancy else: f.cfg.buoyancy
        acc = acc + evalBoussinesqAccel(bDef, f.temp[i], f.cfg.gravity)
      if useVaporPlume:
        let vp = if f.isMultiphase: f.phases[int(f.phaseId[i])].vaporPlume else: f.cfg.vaporPlume
        let fv = f.vaporFrac[i]
        acc = acc + evalVaporBuoyancyAccel(vp, fv, f.cfg.gravity)
        let vStar = f.vel[i] + acc * subDt
        let damp = evalSemiImplicitDragFactor(vp, fv, length(f.vel[i]), gMagPlume, subDt)
        f.vel[i] = vStar * damp
      else:
        f.vel[i] = f.vel[i] + acc * subDt
      let p = f.pos[i] + f.vel[i] * subDt
      f.scratch.predX[i] = p.x
      f.scratch.predY[i] = p.y
      f.scratch.predZ[i] = p.z

  # 2. Rebuild fluid SoA hash grid & ContigSlab neighbor queries
  f.fluidGrid.rebuildFluidGridSoa(
    f.scratch.predX.toOpenArray(0, nf - 1),
    f.scratch.predY.toOpenArray(0, nf - 1),
    f.scratch.predZ.toOpenArray(0, nf - 1),
  )
  queryFluidNeighborsSlabImpl(
    f.fluidGrid,
    f.scratch.predX.toOpenArray(0, nf - 1),
    f.scratch.predY.toOpenArray(0, nf - 1),
    f.scratch.predZ.toOpenArray(0, nf - 1),
    f.kernel.h, true, f.scratch.ffSlab, poolPtr,
  )
  if hasStatic:
    queryFluidNeighborsSlabImpl(
      f.staticGrid,
      f.scratch.predX.toOpenArray(0, nf - 1),
      f.scratch.predY.toOpenArray(0, nf - 1),
      f.scratch.predZ.toOpenArray(0, nf - 1),
      f.kernel.h, false, f.scratch.sbSlab, poolPtr,
    )
  else:
    f.scratch.sbSlab.active = false
    f.scratch.sbSlab.hasOverflow = false

  # 3. Zero warm-start Lagrange multipliers
  for i in 0 ..< nf:
    f.scratch.lam[i] = T(0)

  if not f.isMultiphase:
    # Zero-overhead single-phase fast path
    var ctx = SimdPbfCtx[T](
      m: f.particleMass, invM: f.invParticleMass,
      rho0: f.cfg.restDensity, invRho0: T(1) / f.cfg.restDensity,
      wSelf: f.kernel.wZero, omega: f.cfg.jacobiOmega,
      alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps,
      xsphC: f.cfg.xsphViscosity, vortEps: f.cfg.vorticityEps, subDt: subDt,
      cW: f.kernel.cW, cGradW: f.kernel.cGradW, invH: f.kernel.invH, h2: f.kernel.h2,
      px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
      py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
      pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
      vx: cast[ptr UncheckedArray[T]](addr f.scratch.velX[0]),
      vy: cast[ptr UncheckedArray[T]](addr f.scratch.velY[0]),
      vz: cast[ptr UncheckedArray[T]](addr f.scratch.velZ[0]),
      dpx: cast[ptr UncheckedArray[T]](addr f.scratch.dpX[0]),
      dpy: cast[ptr UncheckedArray[T]](addr f.scratch.dpY[0]),
      dpz: cast[ptr UncheckedArray[T]](addr f.scratch.dpZ[0]),
      vortX: cast[ptr UncheckedArray[T]](addr f.scratch.vortX[0]),
      vortY: cast[ptr UncheckedArray[T]](addr f.scratch.vortY[0]),
      vortZ: cast[ptr UncheckedArray[T]](addr f.scratch.vortZ[0]),
      vortMag: cast[ptr UncheckedArray[T]](addr f.scratch.vortMag[0]),
      lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
      dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
      rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
      sbx: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
      sby: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
      sbz: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
      sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
      hasStatic: hasStatic,
      ffMax: f.scratch.ffSlab.maxSlab, sbMax: f.scratch.sbSlab.maxSlab,
      ffCnt: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]),
      ffSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]),
      ffOvOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]),
      ffOvIdx: if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
      sbCnt: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
      sbSlab: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
      sbOvOff: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
      sbOvIdx: if hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
      ffHasOv: f.scratch.ffSlab.hasOverflow, sbHasOv: hasStatic and f.scratch.sbSlab.hasOverflow,
    )

    if useThermExp:
      f.populateThermVol0()
      var teCtx = ThermExpCtx[T](
        n: nf, invMSingle: f.invParticleMass, mSingle: f.particleMass,
        rho0Ref: f.cfg.restDensity, invRho0Ref: T(1) / f.cfg.restDensity,
        wSelf: f.kernel.wZero, omega: f.cfg.jacobiOmega,
        alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps,
        h2: f.kernel.h2, invH: f.kernel.invH, cW: f.kernel.cW, cGradW: f.kernel.cGradW,
        isMultiphase: false, useSlab: true,
        ffHasOv: f.scratch.ffSlab.hasOverflow, hasStatic: hasStatic,
        sbHasOv: hasStatic and f.scratch.sbSlab.hasOverflow,
        ffMax: f.scratch.ffSlab.maxSlab, sbMax: f.scratch.sbSlab.maxSlab,
        kernel: f.kernel,
        px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
        py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
        pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
        dpx: cast[ptr UncheckedArray[T]](addr f.scratch.dpX[0]),
        dpy: cast[ptr UncheckedArray[T]](addr f.scratch.dpY[0]),
        dpz: cast[ptr UncheckedArray[T]](addr f.scratch.dpZ[0]),
        lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
        dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
        rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
        thermVol0: cast[ptr UncheckedArray[T]](addr f.scratch.thermVol0[0]),
        sbx: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
        sby: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
        sbz: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
        sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
        ffCnt: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]),
        ffSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]),
        ffOvOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]),
        ffOvIdx: if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
        sbCnt: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
        sbSlab: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
        sbOvOff: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
        sbOvIdx: if hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
      )
      for _ in 0 ..< nIter:
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, thermExpPassAWorker[T], addr teCtx)
          poolPtr[].parallelFor(nf, 64, thermExpPassBWorker[T], addr teCtx)
          poolPtr[].parallelFor(nf, 128, simdApplyDpWorker[T], addr ctx)
        else:
          thermExpPassAWorker[T](0, nf, addr teCtx)
          thermExpPassBWorker[T](0, nf, addr teCtx)
          simdApplyDpWorker[T](0, nf, addr ctx)
    else:
      for _ in 0 ..< nIter:
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, simdPassAWorker[T], addr ctx)
          poolPtr[].parallelFor(nf, 64, simdPassBWorker[T], addr ctx)
          poolPtr[].parallelFor(nf, 128, simdApplyDpWorker[T], addr ctx)
        else:
          simdPassAWorker[T](0, nf, addr ctx)
          simdPassBWorker[T](0, nf, addr ctx)
          simdApplyDpWorker[T](0, nf, addr ctx)

    if f.cfg.granular.enabled:
      applyMacklinGranularFriction(f, true, poolPtr)

    for i in 0 ..< nf:
      let pxi = f.scratch.predX[i]
      let pyi = f.scratch.predY[i]
      let pzi = f.scratch.predZ[i]
      let vxi = (pxi - f.pos[i].x) * invSubDt
      let vyi = (pyi - f.pos[i].y) * invSubDt
      let vzi = (pzi - f.pos[i].z) * invSubDt
      f.scratch.velX[i] = vxi
      f.scratch.velY[i] = vyi
      f.scratch.velZ[i] = vzi
      f.pos[i] = vec3(pxi, pyi, pzi)
      f.vel[i] = vec3(vxi, vyi, vzi)

    if useMar or useInt or useSurfBc or useWet:
      computeSurfaceUnityGrad(f, true, poolPtr, computeWallGrad = useWet)
    if f.hasActiveSoot():
      discard applySootKineticsAndDiffusionSubstep(f, subDt, true, poolPtr)
    if f.hasActiveTwoStepCombustion():
      applyTwoStepCombustionSubstep(f, subDt, poolPtr)
    if f.hasActiveSootThermophoresis():
      applySootThermophoresisSubstep(f, subDt, true, poolPtr)
    if f.hasActiveWallSootOxidation():
      applyWallSootBurnOffSubstep(f, subDt, true, poolPtr)
    let didSpall = f.hasActiveWallSootSpallation()
    if didSpall:
      applyWallSootSpallationSubstep(f, subDt, true, poolPtr)
    if f.hasActiveFlakeTransport():
      applyFlakeTransportSubstep(f, subDt, f.cfg.gravity, true, didSpall, poolPtr)
    if f.hasActiveFlakePbe():
      applyFlakePbeSubstep(f, subDt, true, poolPtr)
    if f.hasActiveBedResuspension():
      applyShieldsBedResuspensionSubstep(f, subDt, true, didSpall)
    if f.hasActiveThermal():
      f.lastThermalIters = applyThermalImplicitPcg(f, subDt, true, poolPtr)
    else:
      f.lastThermalIters = 0
      # Slice 31: multi-species NCG diffusion & pressure-driven cavitation (no-op when disabled)
      if f.hasActiveNcg():
        f.lastSpeciesIters = applySpeciesDiffusionImplicitPcg(f, subDt, true, poolPtr)
      if f.hasActiveBjerknes():
        applySecondaryBjerknesSubstep(f, subDt, true, poolPtr)
      if f.hasActiveCavitation():
        applyCavitationSubstep(f, subDt, zeroVec3[T](), poolPtr)
    if f.hasActiveDarcy():
      f.updateDarcyAlpha()
    if useMar or useInt:
      applyMarangoniCss(f, subDt, true, poolPtr)
    if useWet:
      applyTripleLineWetting(f, subDt, poolPtr, useSlabOverride = 1)

    if f.hasActiveImplicitVelocitySolve():
      f.lastRheologyIters = applyRheologyImplicitPcg(f, subDt, true, poolPtr)
      for i in 0 ..< nf:
        f.scratch.velX[i] = f.vel[i].x
        f.scratch.velY[i] = f.vel[i].y
        f.scratch.velZ[i] = f.vel[i].z
    else:
      f.lastRheologyIters = 0

    if f.cfg.vorticityEps > T(0) or f.cfg.xsphViscosity > T(0):
      if f.cfg.vorticityEps > T(0):
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, simdVortCurlWorker[T], addr ctx)
        else:
          simdVortCurlWorker[T](0, nf, addr ctx)
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, simdVortXsphWorker[T], addr ctx)
      else:
        simdVortXsphWorker[T](0, nf, addr ctx)
      for i in 0 ..< nf:
        f.vel[i] = vec3(f.scratch.dpX[i], f.scratch.dpY[i], f.scratch.dpZ[i])
    else:
      for i in 0 ..< nf:
        f.vel[i] = vec3(f.scratch.velX[i], f.scratch.velY[i], f.scratch.velZ[i])
  else:
    # Multiphase volume-fraction ContigSlab + Simd4 path
    let sp = f.cfg.particleSpacing
    let vol0 = sp * sp * sp
    let hasCohesion = f.cohesionMatrix.len == f.phases.len * f.phases.len and f.phases.len > 0
    var anyXsph = false
    var anyVort = false
    for p in 0 ..< f.phases.len:
      if f.phases[p].xsphViscosity > T(0): anyXsph = true
      if f.phases[p].vorticityEps > T(0): anyVort = true

    var ctx = SimdMpPbfCtx[T](
      vol0: vol0, invRho0Ref: T(1) / f.cfg.restDensity,
      wSelf: f.kernel.wZero, omega: f.cfg.jacobiOmega,
      alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps, subDt: subDt,
      cW: f.kernel.cW, cGradW: f.kernel.cGradW, invH: f.kernel.invH,
      h: f.kernel.h, h2: f.kernel.h2, normEps: normEps,
      px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
      py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
      pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
      vx: cast[ptr UncheckedArray[T]](addr f.scratch.velX[0]),
      vy: cast[ptr UncheckedArray[T]](addr f.scratch.velY[0]),
      vz: cast[ptr UncheckedArray[T]](addr f.scratch.velZ[0]),
      dpx: cast[ptr UncheckedArray[T]](addr f.scratch.dpX[0]),
      dpy: cast[ptr UncheckedArray[T]](addr f.scratch.dpY[0]),
      dpz: cast[ptr UncheckedArray[T]](addr f.scratch.dpZ[0]),
      vortX: cast[ptr UncheckedArray[T]](addr f.scratch.vortX[0]),
      vortY: cast[ptr UncheckedArray[T]](addr f.scratch.vortY[0]),
      vortZ: cast[ptr UncheckedArray[T]](addr f.scratch.vortZ[0]),
      vortMag: cast[ptr UncheckedArray[T]](addr f.scratch.vortMag[0]),
      lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
      dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
      rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
      pMass: cast[ptr UncheckedArray[T]](addr f.pMass[0]),
      pInvMass: cast[ptr UncheckedArray[T]](addr f.pInvMass[0]),
      phaseId: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]),
      phases: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]),
      nPhases: f.phases.len,
      cohesionMat: if hasCohesion: cast[ptr UncheckedArray[T]](addr f.cohesionMatrix[0]) else: nil,
      hasCohesion: hasCohesion,
      sbx: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
      sby: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
      sbz: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
      sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
      hasStatic: hasStatic,
      ffMax: f.scratch.ffSlab.maxSlab, sbMax: f.scratch.sbSlab.maxSlab,
      ffCnt: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]),
      ffSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]),
      ffOvOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]),
      ffOvIdx: if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
      sbCnt: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
      sbSlab: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
      sbOvOff: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
      sbOvIdx: if hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
      ffHasOv: f.scratch.ffSlab.hasOverflow, sbHasOv: hasStatic and f.scratch.sbSlab.hasOverflow,
    )

    if useThermExp:
      f.populateThermVol0()
      var teCtx = ThermExpCtx[T](
        n: nf, invMSingle: f.invParticleMass, mSingle: f.particleMass,
        rho0Ref: f.cfg.restDensity, invRho0Ref: T(1) / f.cfg.restDensity,
        wSelf: f.kernel.wZero, omega: f.cfg.jacobiOmega,
        alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps,
        h2: f.kernel.h2, invH: f.kernel.invH, cW: f.kernel.cW, cGradW: f.kernel.cGradW,
        isMultiphase: true, useSlab: true,
        ffHasOv: f.scratch.ffSlab.hasOverflow, hasStatic: hasStatic,
        sbHasOv: hasStatic and f.scratch.sbSlab.hasOverflow,
        ffMax: f.scratch.ffSlab.maxSlab, sbMax: f.scratch.sbSlab.maxSlab,
        kernel: f.kernel,
        px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
        py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
        pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
        dpx: cast[ptr UncheckedArray[T]](addr f.scratch.dpX[0]),
        dpy: cast[ptr UncheckedArray[T]](addr f.scratch.dpY[0]),
        dpz: cast[ptr UncheckedArray[T]](addr f.scratch.dpZ[0]),
        lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
        dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
        rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
        thermVol0: cast[ptr UncheckedArray[T]](addr f.scratch.thermVol0[0]),
        pMass: cast[ptr UncheckedArray[T]](addr f.pMass[0]),
        pInvMass: cast[ptr UncheckedArray[T]](addr f.pInvMass[0]),
        sbx: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
        sby: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
        sbz: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
        sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
        ffCnt: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]),
        ffSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]),
        ffOvOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]),
        ffOvIdx: if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
        sbCnt: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
        sbSlab: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
        sbOvOff: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
        sbOvIdx: if hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
      )
      for _ in 0 ..< nIter:
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, thermExpPassAWorker[T], addr teCtx)
          poolPtr[].parallelFor(nf, 64, thermExpPassBWorker[T], addr teCtx)
          poolPtr[].parallelFor(nf, 128, simdMpApplyDpWorker[T], addr ctx)
        else:
          thermExpPassAWorker[T](0, nf, addr teCtx)
          thermExpPassBWorker[T](0, nf, addr teCtx)
          simdMpApplyDpWorker[T](0, nf, addr ctx)
    else:
      for _ in 0 ..< nIter:
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, simdMultiphasePassAWorker[T], addr ctx)
          poolPtr[].parallelFor(nf, 64, simdMultiphasePassBWorker[T], addr ctx)
          poolPtr[].parallelFor(nf, 128, simdMpApplyDpWorker[T], addr ctx)
        else:
          simdMultiphasePassAWorker[T](0, nf, addr ctx)
          simdMultiphasePassBWorker[T](0, nf, addr ctx)
          simdMpApplyDpWorker[T](0, nf, addr ctx)

    if f.cfg.granular.enabled:
      applyMacklinGranularFriction(f, true, poolPtr)

    for i in 0 ..< nf:
      let pxi = f.scratch.predX[i]
      let pyi = f.scratch.predY[i]
      let pzi = f.scratch.predZ[i]
      let vxi = (pxi - f.pos[i].x) * invSubDt
      let vyi = (pyi - f.pos[i].y) * invSubDt
      let vzi = (pzi - f.pos[i].z) * invSubDt
      f.scratch.velX[i] = vxi
      f.scratch.velY[i] = vyi
      f.scratch.velZ[i] = vzi
      f.pos[i] = vec3(pxi, pyi, pzi)
      f.vel[i] = vec3(vxi, vyi, vzi)

    if useMar or useInt or useSurfBc or useWet:
      computeSurfaceUnityGrad(f, true, poolPtr, computeWallGrad = useWet)
    if f.hasActiveSoot():
      discard applySootKineticsAndDiffusionSubstep(f, subDt, true, poolPtr)
    if f.hasActiveTwoStepCombustion():
      applyTwoStepCombustionSubstep(f, subDt, poolPtr)
    if f.hasActiveSootThermophoresis():
      applySootThermophoresisSubstep(f, subDt, true, poolPtr)
    if f.hasActiveWallSootOxidation():
      applyWallSootBurnOffSubstep(f, subDt, true, poolPtr)
    let didSpall = f.hasActiveWallSootSpallation()
    if didSpall:
      applyWallSootSpallationSubstep(f, subDt, true, poolPtr)
    if f.hasActiveFlakeTransport():
      applyFlakeTransportSubstep(f, subDt, f.cfg.gravity, true, didSpall, poolPtr)
    if f.hasActiveFlakePbe():
      applyFlakePbeSubstep(f, subDt, true, poolPtr)
    if f.hasActiveBedResuspension():
      applyShieldsBedResuspensionSubstep(f, subDt, true, didSpall)
    if f.hasActiveThermal():
      f.lastThermalIters = applyThermalImplicitPcg(f, subDt, true, poolPtr)
    else:
      f.lastThermalIters = 0
      # Slice 31: multi-species NCG diffusion & pressure-driven cavitation (no-op when disabled)
      if f.hasActiveNcg():
        f.lastSpeciesIters = applySpeciesDiffusionImplicitPcg(f, subDt, true, poolPtr)
      if f.hasActiveBjerknes():
        applySecondaryBjerknesSubstep(f, subDt, true, poolPtr)
      if f.hasActiveCavitation():
        applyCavitationSubstep(f, subDt, zeroVec3[T](), poolPtr)
    if f.hasActiveDarcy():
      f.updateDarcyAlpha()
    if useMar or useInt:
      applyMarangoniCss(f, subDt, true, poolPtr)
    if useWet:
      applyTripleLineWetting(f, subDt, poolPtr, useSlabOverride = 1)

    if f.hasActiveImplicitVelocitySolve():
      f.lastRheologyIters = applyRheologyImplicitPcg(f, subDt, true, poolPtr)
      for i in 0 ..< nf:
        f.scratch.velX[i] = f.vel[i].x
        f.scratch.velY[i] = f.vel[i].y
        f.scratch.velZ[i] = f.vel[i].z
    else:
      f.lastRheologyIters = 0

    if anyXsph or anyVort or hasCohesion:
      if anyVort:
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, simdMpVortCurlWorker[T], addr ctx)
        else:
          simdMpVortCurlWorker[T](0, nf, addr ctx)
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, simdMpVortXsphCohesionWorker[T], addr ctx)
      else:
        simdMpVortXsphCohesionWorker[T](0, nf, addr ctx)
      for i in 0 ..< nf:
        f.vel[i] = vec3(f.scratch.dpX[i], f.scratch.dpY[i], f.scratch.dpZ[i])
    else:
      for i in 0 ..< nf:
        f.vel[i] = vec3(f.scratch.velX[i], f.scratch.velY[i], f.scratch.velZ[i])

proc stepSubstepCsr[T: SomeFloat](
  f: var PbfFluidSystem[T];
  subDt: T;
  poolPtr: ptr ForkJoinPool;
) =
  let nf = f.pos.len
  let nIter = max(1, f.cfg.iterations)
  let invSubDt = T(1) / subDt
  let alphaTilde = f.cfg.compliance / (subDt * subDt)
  let normEps = when T is float32: T(1e-6) else: T(1e-12)
  let hasStatic = f.staticBoundaryPos.len > 0

  let useBouss = f.hasActiveBoussinesq()
  let useThermExp = f.hasActiveThermalExpansion()
  let useMar = f.hasActiveMarangoni()
  let useInt = f.hasActiveInterfacialTension()
  let useSurfBc = f.hasActiveThermalSurfaceBc()
  let useWet = f.hasActiveWetting()
  let useVaporPlume = f.hasActiveVaporPlume()
  if (useBouss or useThermExp or useMar or useInt or f.hasActiveThermal()) and f.temp.len != nf:
    let tDef = if f.isMultiphase and f.phases.len > 0: f.phases[0].thermal.tRef else: f.cfg.thermal.tRef
    f.initThermalState(tDef)
  if useVaporPlume and f.vaporFrac.len != nf:
    f.vaporFrac.setLen(nf)
  let gMagPlume = if useVaporPlume: length(f.cfg.gravity) else: T(0)

  # 1. Symplectic velocity prediction & position prediction (+ opt-in Boussinesq & vapor-plume buoyancy/drag)
  for i in 0 ..< nf:
    var acc = f.cfg.gravity
    if useBouss:
      let bDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].buoyancy else: f.cfg.buoyancy
      acc = acc + evalBoussinesqAccel(bDef, f.temp[i], f.cfg.gravity)
    if useVaporPlume:
      let vp = if f.isMultiphase: f.phases[int(f.phaseId[i])].vaporPlume else: f.cfg.vaporPlume
      let fv = f.vaporFrac[i]
      acc = acc + evalVaporBuoyancyAccel(vp, fv, f.cfg.gravity)
      let vStar = f.vel[i] + acc * subDt
      let damp = evalSemiImplicitDragFactor(vp, fv, length(f.vel[i]), gMagPlume, subDt)
      f.vel[i] = vStar * damp
    else:
      f.vel[i] = f.vel[i] + acc * subDt
    f.scratch.pred[i] = f.pos[i] + f.vel[i] * subDt
  f.clampPredictedPositions()

  # 2. Rebuild fluid hash grid & 2-pass CSR neighbor queries
  f.fluidGrid.rebuildFluidGrid(f.scratch.pred.toOpenArray(0, nf - 1))
  if poolPtr != nil:
    f.fluidGrid.queryFluidNeighborsParallel(
      f.scratch.pred.toOpenArray(0, nf - 1),
      f.scratch.pred.toOpenArray(0, nf - 1),
      f.kernel.h, true,
      f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx,
      poolPtr[],
    )
    if hasStatic:
      f.staticGrid.queryFluidNeighborsParallel(
        f.scratch.pred.toOpenArray(0, nf - 1),
        f.staticBoundaryPos,
        f.kernel.h, false,
        f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx,
        poolPtr[],
      )
    else:
      for i in 0 .. nf: f.scratch.sbOff[i] = 0'i32
  else:
    f.fluidGrid.queryFluidNeighbors(
      f.scratch.pred.toOpenArray(0, nf - 1),
      f.scratch.pred.toOpenArray(0, nf - 1),
      f.kernel.h, true,
      f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx,
    )
    if hasStatic:
      f.staticGrid.queryFluidNeighbors(
        f.scratch.pred.toOpenArray(0, nf - 1),
        f.staticBoundaryPos,
        f.kernel.h, false,
        f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx,
      )
    else:
      for i in 0 .. nf: f.scratch.sbOff[i] = 0'i32

  # 3. Zero warm-start Lagrange multipliers
  for i in 0 ..< nf:
    f.scratch.lam[i] = T(0)

  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  let hasCohesion = f.isMultiphase and f.cohesionMatrix.len == f.phases.len * f.phases.len and f.phases.len > 0

  var ctx = PbfWorkerCtx[T](
    n: nf,
    m: f.particleMass,
    invM: f.invParticleMass,
    rho0: f.cfg.restDensity,
    invRho0: T(1) / f.cfg.restDensity,
    wSelf: f.kernel.wZero,
    omega: f.cfg.jacobiOmega,
    alphaTilde: alphaTilde,
    relaxEps: f.cfg.relaxationEps,
    subDt: subDt,
    invSubDt: invSubDt,
    xsphC: f.cfg.xsphViscosity,
    vortEps: f.cfg.vorticityEps,
    normEps: normEps,
    kernel: f.kernel,
    pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    pred: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.pred[0]),
    vel: cast[ptr UncheckedArray[Vec3[T]]](addr f.vel[0]),
    dp: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.dp[0]),
    vort: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.vort[0]),
    lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
    dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
    rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    vortMag: cast[ptr UncheckedArray[T]](addr f.scratch.vortMag[0]),
    ffOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]),
    ffIdx: if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
    sbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]),
    sbIdx: if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
    sbPos: if hasStatic: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
    sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
    vol0: vol0,
    pMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    pInvMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pInvMass[0]) else: nil,
    phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if f.isMultiphase: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    nPhases: f.phases.len,
    cohesionMat: if hasCohesion: cast[ptr UncheckedArray[T]](addr f.cohesionMatrix[0]) else: nil,
    hasCohesion: hasCohesion,
  )

  # 4. XPBD-PBF density constraint iterations
  if useThermExp:
    f.populateThermVol0()
    var teCtx = ThermExpCtx[T](
      n: nf, invMSingle: f.invParticleMass, mSingle: f.particleMass,
      rho0Ref: f.cfg.restDensity, invRho0Ref: T(1) / f.cfg.restDensity,
      wSelf: f.kernel.wZero, omega: f.cfg.jacobiOmega,
      alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps,
      h2: f.kernel.h2, invH: f.kernel.invH, cW: f.kernel.cW, cGradW: f.kernel.cGradW,
      isMultiphase: f.isMultiphase, useSlab: false,
      hasStatic: hasStatic, kernel: f.kernel,
      posPred: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.pred[0]),
      dpVec: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.dp[0]),
      lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
      dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
      rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
      thermVol0: cast[ptr UncheckedArray[T]](addr f.scratch.thermVol0[0]),
      pMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
      pInvMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pInvMass[0]) else: nil,
      sbPos: if hasStatic: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
      sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
      ffOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]),
      ffIdx: if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
      sbOff: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]) else: nil,
      sbIdx: if hasStatic and f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
    )
    for _ in 0 ..< nIter:
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, thermExpPassAWorker[T], addr teCtx)
        poolPtr[].parallelFor(nf, 64, thermExpPassBWorker[T], addr teCtx)
        poolPtr[].parallelFor(nf, 128, pbfApplyDpWorker[T], addr ctx)
      else:
        thermExpPassAWorker[T](0, nf, addr teCtx)
        thermExpPassBWorker[T](0, nf, addr teCtx)
        pbfApplyDpWorker[T](0, nf, addr ctx)
  elif f.isMultiphase:
    for _ in 0 ..< nIter:
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, pbfMultiphasePassAWorker[T], addr ctx)
        poolPtr[].parallelFor(nf, 64, pbfMultiphasePassBWorker[T], addr ctx)
        poolPtr[].parallelFor(nf, 128, pbfApplyDpWorker[T], addr ctx)
      else:
        pbfMultiphasePassAWorker[T](0, nf, addr ctx)
        pbfMultiphasePassBWorker[T](0, nf, addr ctx)
        pbfApplyDpWorker[T](0, nf, addr ctx)
  elif f.cfg.solverMode == psmJacobi:
    for _ in 0 ..< nIter:
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, pbfPassAWorker[T], addr ctx)
        poolPtr[].parallelFor(nf, 64, pbfPassBWorker[T], addr ctx)
        poolPtr[].parallelFor(nf, 128, pbfApplyDpWorker[T], addr ctx)
      else:
        pbfPassAWorker[T](0, nf, addr ctx)
        pbfPassBWorker[T](0, nf, addr ctx)
        pbfApplyDpWorker[T](0, nf, addr ctx)
  else:
    for _ in 0 ..< nIter:
      f.solveGaussSeidelIter(alphaTilde)

  if f.cfg.granular.enabled:
    applyMacklinGranularFriction(f, false, poolPtr)

  # 5. Velocity & position commit from constrained positions
  for i in 0 ..< nf:
    f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt
    f.pos[i] = f.scratch.pred[i]

  # 5b. Shared surface unity gradient, Thermal/Surface-BC PCG, Darcy & Conservative CSS (CSR)
  if useMar or useInt or useSurfBc or useWet:
    computeSurfaceUnityGrad(f, false, poolPtr, computeWallGrad = useWet)
  if f.hasActiveSoot():
    discard applySootKineticsAndDiffusionSubstep(f, subDt, false, poolPtr)
  if f.hasActiveTwoStepCombustion():
    applyTwoStepCombustionSubstep(f, subDt, poolPtr)
  if f.hasActiveSootThermophoresis():
    applySootThermophoresisSubstep(f, subDt, false, poolPtr)
  if f.hasActiveWallSootOxidation():
    applyWallSootBurnOffSubstep(f, subDt, false, poolPtr)
  let didSpall = f.hasActiveWallSootSpallation()
  if didSpall:
    applyWallSootSpallationSubstep(f, subDt, false, poolPtr)
  if f.hasActiveFlakeTransport():
    applyFlakeTransportSubstep(f, subDt, f.cfg.gravity, false, didSpall, poolPtr)
  if f.hasActiveFlakePbe():
    applyFlakePbeSubstep(f, subDt, false, poolPtr)
  if f.hasActiveBedResuspension():
    applyShieldsBedResuspensionSubstep(f, subDt, false, didSpall)
  if f.hasActiveThermal():
    f.lastThermalIters = applyThermalImplicitPcg(f, subDt, false, poolPtr)
  else:
    f.lastThermalIters = 0
    # Slice 31: multi-species NCG diffusion & pressure-driven cavitation (no-op when disabled)
    if f.hasActiveNcg():
      f.lastSpeciesIters = applySpeciesDiffusionImplicitPcg(f, subDt, false, poolPtr)
    if f.hasActiveBjerknes():
      applySecondaryBjerknesSubstep(f, subDt, false, poolPtr)
    if f.hasActiveCavitation():
      applyCavitationSubstep(f, subDt, zeroVec3[T](), poolPtr)
  if f.hasActiveDarcy():
    f.updateDarcyAlpha()
  if useMar or useInt:
    applyMarangoniCss(f, subDt, false, poolPtr)
  if useWet:
    applyTripleLineWetting(f, subDt, poolPtr, useSlabOverride = 0)

  if f.hasActiveImplicitVelocitySolve():
    f.lastRheologyIters = applyRheologyImplicitPcg(f, subDt, false, poolPtr)
  else:
    f.lastRheologyIters = 0

  # 6. Vorticity confinement + XSPH viscosity (+ inter-phase cohesion)
  if f.isMultiphase:
    var anyXsph = false
    var anyVort = false
    for p in 0 ..< f.phases.len:
      if f.phases[p].xsphViscosity > T(0): anyXsph = true
      if f.phases[p].vorticityEps > T(0): anyVort = true
    if anyXsph or anyVort or hasCohesion:
      if anyVort:
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, pbfVortCurlWorker[T], addr ctx)
        else:
          pbfVortCurlWorker[T](0, nf, addr ctx)
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, pbfMpVortXsphCohesionWorker[T], addr ctx)
      else:
        pbfMpVortXsphCohesionWorker[T](0, nf, addr ctx)
      for i in 0 ..< nf:
        f.vel[i] = f.scratch.dp[i]
  elif f.cfg.vorticityEps > T(0) or f.cfg.xsphViscosity > T(0):
    if f.cfg.vorticityEps > T(0):
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, pbfVortCurlWorker[T], addr ctx)
      else:
        pbfVortCurlWorker[T](0, nf, addr ctx)
    if poolPtr != nil:
      poolPtr[].parallelFor(nf, 64, pbfVortXsphWorker[T], addr ctx)
    else:
      pbfVortXsphWorker[T](0, nf, addr ctx)
    for i in 0 ..< nf:
      f.vel[i] = f.scratch.dp[i]

  # (Positions already committed in Step 5 before rheology PCG)

proc stepImpl[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T; poolPtr: ptr ForkJoinPool) =
  let nf = f.pos.len
  if nf == 0 or dt <= T(0):
    f.lastSubsteps = 0
    return

  f.ensureFluidScratch()
  f.refreshStaticGridIfDirty()
  if f.cfg.mortonSortInterval > 0 and (f.stepCounter mod f.cfg.mortonSortInterval) == 0:
    f.sortParticlesMorton()
  inc f.stepCounter
  if f.fluidGrid.tableSize < nf * 2:
    f.fluidGrid = initFluidHashGrid[T](f.kernel.h, nf)

  let useSlab = f.cfg.useSlabSimd and f.cfg.kernelKind == fkWendlandC2 and f.cfg.solverMode == psmJacobi
  if useSlab:
    let ms = max(1'i32, f.cfg.slabMaxPerParticle)
    f.scratch.ffSlab.maxSlab = ms
    f.scratch.sbSlab.maxSlab = ms
  else:
    f.scratch.ffSlab.active = false
    f.scratch.sbSlab.active = false

  if f.cfg.enableCfl and f.cfg.cflMode == pcmMidFrame:
    # Design B: mid-frame dynamic CFL substepping (+ opt-in multi-physics CFL)
    let minSub = max(1, f.cfg.cflMinSubsteps)
    let maxSub = max(minSub, f.cfg.cflMaxSubsteps)
    let dx = f.cfg.particleSpacing
    let cfl = if f.cfg.cflFactor > T(0): f.cfg.cflFactor else: T(0.45)
    let gMag = length(f.cfg.gravity)
    let vGravChar = sqrt(dx * gMag)
    let mp = f.cfg.multiPhysicsCfl
    let anyMp = mp.enableCapillary or mp.enableMarangoni or mp.enableBuoyancy
    let cCapEff = if mp.cCap > T(0): mp.cCap else: T(0.25)
    let h = f.kernel.h
    let dtMin = dt / T(maxSub)
    let dtMax = dt / T(minSub)
    let tEps = dt * T(1e-6)
    var tRem = dt
    var steps = 0
    while tRem > tEps and steps < maxSub:
      var maxV2 = T(0)
      for i in 0 ..< nf:
        let v2 = lengthSq(f.vel[i])
        if v2 > maxV2: maxV2 = v2
      var subDt: T
      if not anyMp:
        let vMax = max(sqrt(maxV2) + gMag * min(tRem, dtMax), vGravChar)
        subDt = if vMax > T(1e-12): (cfl * dx) / vMax else: dtMax
      else:
        let b = collectMultiPhysicsCflBounds(f)
        let gEff =
          if mp.enableBuoyancy and b.betaMax > T(0) and b.dTMax > T(0):
            gMag * (T(1) + b.betaMax * b.dTMax)
          else:
            gMag
        let vMax = max(sqrt(maxV2) + gEff * min(tRem, dtMax), sqrt(dx * gEff))
        subDt = if vMax > T(1e-12): (cfl * dx) / vMax else: dtMax
        if mp.enableCapillary and b.sigmaMax > T(0) and b.rhoMin > T(0) and h > T(0):
          let dtCap = cCapEff * sqrt((b.rhoMin * h * h * h) / (T(2) * T(PI) * b.sigmaMax))
          if dtCap < subDt: subDt = dtCap
        if mp.enableMarangoni and b.sigmaTMax > T(0) and b.dTMax > T(0) and b.rhoMin > T(0) and h > T(0):
          let dtMar = cCapEff * sqrt((b.rhoMin * h * h * h) / (b.sigmaTMax * b.dTMax))
          if dtMar < subDt: subDt = dtMar
      subDt = clamp(subDt, dtMin, dtMax)
      if steps + 1 == maxSub or subDt >= tRem * T(0.999999):
        subDt = tRem
      if useSlab:
        stepSubstepSlab(f, subDt, poolPtr)
      else:
        stepSubstepCsr(f, subDt, poolPtr)
      tRem -= subDt
      inc steps
    f.lastSubsteps = steps
  else:
    let nSub = if f.cfg.enableCfl: computeCflSubsteps(f, dt) else: max(1, f.cfg.substeps)
    let subDt = dt / T(nSub)
    for _ in 0 ..< nSub:
      if useSlab:
        stepSubstepSlab(f, subDt, poolPtr)
      else:
        stepSubstepCsr(f, subDt, poolPtr)
    f.lastSubsteps = nSub

proc step*[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T) =
  ## Advances the fluid system serially by `dt` seconds.
  ## Bitwise-identical to `stepParallel` in `psmJacobi` mode.
  stepImpl(f, dt, nil)

proc stepParallel*[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T; pool: var ForkJoinPool) =
  ## Advances the fluid system by `dt` seconds using `pool`.
  ## Bitwise-identical across `T = 1..8` and serial `step` in `psmJacobi` mode.
  stepImpl(f, dt, addr pool)

func fluidPressureAt*[T: SomeFloat](f: PbfFluidSystem[T]; i: int; subDt: T): T {.inline.} =
  ## Returns physical hydrostatic/dynamic pressure (Pa) at particle `i` from the
  ## XPBD Lagrange multiplier: `P_i = -lambda_i / (vol0 * subDt^2)` (universally exact
  ## for both single-phase and volume-fraction multiphase fluids).
  if i < 0 or i >= f.scratch.lam.len or subDt <= T(0):
    return T(0)
  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  -f.scratch.lam[i] / (vol0 * subDt * subDt)

func fluidStateHash*[T: SomeFloat](f: PbfFluidSystem[T]): uint64 =
  ## Computes a canonical 64-bit FNV-1a hash over all fluid particle positions and velocities.
  var h = initStateHasher()
  h.updateUint64(uint64(f.pos.len))
  if f.isMultiphase and f.phaseId.len == f.pos.len:
    for i in 0 ..< f.pos.len:
      h.update(f.pos[i])
      h.update(f.vel[i])
      h.updateUint64(uint64(f.phaseId[i]))
  else:
    for i in 0 ..< f.pos.len:
      h.update(f.pos[i])
      h.update(f.vel[i])
  if f.hasActiveThermal() and f.temp.len == f.pos.len and f.enthalpy.len == f.pos.len:
    for i in 0 ..< f.pos.len:
      h.update(f.temp[i])
      h.update(f.enthalpy[i])
  if f.hasActiveBoiling() and f.vaporFrac.len == f.pos.len:
    for i in 0 ..< f.pos.len:
      h.update(f.vaporFrac[i])
  if (f.hasActiveSoot() or f.hasActiveWallSootSpallation()) and f.sootFv.len == f.pos.len:
    for i in 0 ..< f.pos.len:
      h.update(f.sootFv[i])
      if f.fuelFrac.len == f.pos.len: h.update(f.fuelFrac[i])
      if f.oxFrac.len == f.pos.len: h.update(f.oxFrac[i])
  if (f.hasActiveParticleCloud() or f.hasActiveWallSootSpallation() or f.hasActiveFlakeTransport()) and f.partFv.len == f.pos.len:
    for i in 0 ..< f.pos.len:
      h.update(f.partFv[i])
  if f.hasActiveFlakeTransport() and f.partFvBins.len == f.pos.len:
    for i in 0 ..< f.pos.len:
      for k in 0 ..< MaxFlakeSizeBins:
        h.update(f.partFvBins[i][k])
  if f.hasActiveTwoStepCombustion() and f.coFrac.len == f.pos.len:
    for i in 0 ..< f.pos.len:
      h.update(f.coFrac[i])
      if f.co2Frac.len == f.pos.len: h.update(f.co2Frac[i])
      if f.h2oFrac.len == f.pos.len: h.update(f.h2oFrac[i])
  if (f.hasActiveSootThermophoresis() or f.hasActiveWallSootOxidation() or f.hasActiveWallSootThermal() or f.hasActiveWallSootSpallation() or f.hasActiveFlakeTransport()) and f.sbFoulVol.len > 0:
    for b in 0 ..< f.sbFoulVol.len:
      h.update(f.sbFoulVol[b])
  if f.hasActiveBedResuspension() and f.sbBedVolBins.len > 0:
    for b in 0 ..< f.sbBedVolBins.len:
      for k in 0 ..< MaxFlakeSizeBins:
        h.update(f.sbBedVolBins[b][k])
  if f.hasActiveBjerknes() and f.cavVdotMean.len == f.pos.len and f.cavSMeanPrev.len == f.pos.len:
    for i in 0 ..< f.pos.len:
      h.update(f.cavVdotMean[i])
      h.update(f.cavSMeanPrev[i])
  h.finish()

proc applyPairwiseLiquidVaporDrag*[T: SomeFloat](
  f: var PbfFluidSystem[T]; subDt: T
) =
  ## Slice 29: momentum-conserving pairwise liquid-vapor semi-implicit drag exchange.
  ## Exchanges equal-and-opposite impulses between neighboring particles with differing vaporFrac.
  let nf = f.pos.len
  if nf <= 1 or subDt <= T(0) or f.vaporFrac.len != nf: return
  let gMag = length(f.cfg.gravity)
  let h2 = f.kernel.h2
  if f.scratch.dp.len < nf: f.scratch.dp.setLen(nf)
  for i in 0 ..< nf: f.scratch.dp[i] = zeroVec3[T]()
  for i in 0 ..< nf:
    let vpI = if f.isMultiphase: f.phases[int(f.phaseId[i])].vaporPlume else: f.cfg.vaporPlume
    if not vpI.enablePairwiseDrag: continue
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let fvI = f.vaporFrac[i]
    for j in (i + 1) ..< nf:
      let fvJ = f.vaporFrac[j]
      let fvMax = max(fvI, fvJ)
      if fvMax <= T(0) or abs(fvI - fvJ) <= T(1e-12): continue
      let r2 = lengthSq(f.pos[i] - f.pos[j])
      if r2 >= h2: continue
      let mj = if f.isMultiphase: f.pMass[j] else: f.particleMass
      let uRel = f.vel[i] - f.vel[j]
      let uMag = length(uRel)
      if uMag <= T(1e-12): continue
      let damp = evalSemiImplicitDragFactor(vpI, fvMax, uMag, gMag, subDt)
      let mRed = (mi * mj) / max(mi + mj, T(1e-30))
      let jImp = uRel * (mRed * (T(1) - damp))
      f.scratch.dp[i] = f.scratch.dp[i] - jImp * (T(1) / max(mi, T(1e-30)))
      f.scratch.dp[j] = f.scratch.dp[j] + jImp * (T(1) / max(mj, T(1e-30)))
  for i in 0 ..< nf:
    f.vel[i] = f.vel[i] + f.scratch.dp[i]

proc prepareFluidNeighbors*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  ## Populates fluid & static-boundary neighbor structures at current particle positions.
  ## Useful for direct operator-level calls (e.g. applyThermalImplicitPcg, applyRheologyImplicitPcg).
  let n = f.pos.len
  if n == 0: return
  f.ensureFluidScratch()
  f.refreshStaticGridIfDirty()
  if f.fluidGrid.tableSize < n * 2:
    f.fluidGrid = initFluidHashGrid[T](f.kernel.h, max(16, n))
  for i in 0 ..< n:
    if f.scratch.rho[i] <= T(0):
      f.scratch.rho[i] = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
    f.scratch.pred[i] = f.pos[i]
    f.scratch.predX[i] = f.pos[i].x
    f.scratch.predY[i] = f.pos[i].y
    f.scratch.predZ[i] = f.pos[i].z
  let hasStatic = f.staticBoundaryPos.len > 0
  let useSlab = f.cfg.useSlabSimd and f.cfg.kernelKind == fkWendlandC2 and f.cfg.solverMode == psmJacobi
  if useSlab:
    let ms = max(1'i32, f.cfg.slabMaxPerParticle)
    f.scratch.ffSlab.reserveSlab(n, ms)
    f.scratch.sbSlab.reserveSlab(n, ms)
    f.fluidGrid.rebuildFluidGridSoa(
      f.scratch.predX.toOpenArray(0, n - 1),
      f.scratch.predY.toOpenArray(0, n - 1),
      f.scratch.predZ.toOpenArray(0, n - 1),
    )
    queryFluidNeighborsSlab(f.fluidGrid, f.scratch.predX.toOpenArray(0, n - 1), f.scratch.predY.toOpenArray(0, n - 1), f.scratch.predZ.toOpenArray(0, n - 1), f.kernel.h, true, f.scratch.ffSlab)
    if hasStatic:
      queryFluidNeighborsSlab(f.staticGrid, f.scratch.predX.toOpenArray(0, n - 1), f.scratch.predY.toOpenArray(0, n - 1), f.scratch.predZ.toOpenArray(0, n - 1), f.kernel.h, false, f.scratch.sbSlab)
    else:
      f.scratch.sbSlab.active = false; f.scratch.sbSlab.hasOverflow = false
  else:
    f.fluidGrid.rebuildFluidGrid(f.scratch.pred.toOpenArray(0, n - 1))
    f.fluidGrid.queryFluidNeighbors(f.scratch.pred.toOpenArray(0, n - 1), f.scratch.pred.toOpenArray(0, n - 1), f.kernel.h, true, f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx)
    if hasStatic:
      f.staticGrid.queryFluidNeighbors(f.scratch.pred.toOpenArray(0, n - 1), f.staticBoundaryPos, f.kernel.h, false, f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx)
    else:
      f.scratch.sbOff.setLen(n + 1)
      for i in 0 .. n: f.scratch.sbOff[i] = 0'i32
      f.scratch.sbIdx.setLen(0)
