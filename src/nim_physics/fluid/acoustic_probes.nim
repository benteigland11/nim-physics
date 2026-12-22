## Retarded-Time Far-Field Monopole Acoustic Probes (ISO 18405)
## Re-exported from Cartograph widget `universal-acoustic-probe3d-nim` (v1.1.0)
## with `Vec3[T]` overloads for seamless integration with `nim_physics`.

import ../math/vec3
import ../../../cg/universal_acoustic_probe3d_nim/src/acoustic_probe3d_lib

export acoustic_probe3d_lib

func initAcousticProbe3D*[T: SomeFloat](
  pos: Vec3[T];
  dtBin: float64;
  capPow2: int;
  rMin = 0.005;
  pRef = 1e-6;
): AcousticProbe3D[T] {.inline.} =
  acoustic_probe3d_lib.initAcousticProbe3D(
    acousticVec3(pos.x, pos.y, pos.z), dtBin, capPow2, rMin, pRef
  )

func depositMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  srcPos: Vec3[T];
  tEmit, cSound, rhoL: float64;
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) {.inline.} =
  acoustic_probe3d_lib.depositMonopoleEvent(
    pr, acousticVec3(srcPos.x, srcPos.y, srcPos.z),
    tEmit, cSound, rhoL, acImpulseSigned, eAcoustic, sPeakPos
  )

func depositAttenuatedMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  srcPos: Vec3[T];
  tEmit, tauEff, ampTrans, zProbe: float64;
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) {.inline.} =
  acoustic_probe3d_lib.depositAttenuatedMonopoleEvent(
    pr, acousticVec3(srcPos.x, srcPos.y, srcPos.z),
    tEmit, tauEff, ampTrans, zProbe, acImpulseSigned, eAcoustic, sPeakPos
  )
