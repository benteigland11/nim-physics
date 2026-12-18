import std/strformat
import morton3d_lib

let code = encodeMorton3D(13'u32, 7'u32, 42'u32)
let dec = decodeMorton3D(code)
echo fmt"encodeMorton3D(13, 7, 42) = 0x{code:016X} -> decoded = ({dec.x}, {dec.y}, {dec.z})"

let sCode = encodeMorton3DSigned(-12'i32, 0'i32, 34'i32)
let sDec = decodeMorton3DSigned(sCode)
echo fmt"encodeMorton3DSigned(-12, 0, 34) = 0x{sCode:016X} -> decoded = ({sDec.x}, {sDec.y}, {sDec.z})"

let rel = mortonCellKeyRelative(-10'i32, 5'i32, 12'i32, -12'i32, 0'i32, 10'i32)
echo fmt"mortonCellKeyRelative((-10,5,12) - (-12,0,10)) = {rel}"
