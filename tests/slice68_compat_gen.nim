## Prints the S68-8 reference hashes. Run once against the Slice 67 tree (see slice68_compat_scenes.nim).
import std/strutils
import nim_physics
import ./slice68_compat_scenes
import ./slice67_nonfinite_fixtures

for name in compatNames:
  echo "compat64 ", name, " ", toHex(compatRun[float64](name, false)), " ", toHex(compatRun[float64](name, true))
  echo "compat32 ", name, " ", toHex(compatRun[float32](name, false)), " ", toHex(compatRun[float32](name, true))
