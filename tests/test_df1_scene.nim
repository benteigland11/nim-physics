## DF-1 G17: two-aircraft 180 s viability scene (vault note 368).
import std/[unittest, os, strformat]
import ./df1_scene

const
  # Measured in cycle 359 on Linux x86_64, Nim 2.4.4, release, --mm:arc.
  GoldenF64 = 17610652545242189723'u64
  GoldenF32 = 11129848435492779864'u64

when isMainModule:
  let output=getEnv("DF1_OUTPUT_DIR")
  proc record(r:sink Df1Result): Df1Result =
    stdout.write df1Summary(r)
    flushFile(stdout)
    if output.len>0: writeDf1(r,output)
    r

  template precisionScene(F: typedesc; base, wind: var Df1Result; golden: uint64) =
    suite "DF-1 scene "&df1Precision[F]():
      test "G17 baseline parallel and serial":
        base=record(runDf1Scene[F](parallel=true))
        let serial=record(runDf1Scene[F](parallel=false))
        check base.failures.len==0
        check serial.failures.len==0
        check base.teamSubsteps==uint64(10800*4)
        check df1SameTrace(base,serial)
        check base.finalHash==golden
        check serial.finalHash==golden
      test "G17 crosswind":
        wind=record(runDf1Scene[F](parallel=true,crosswind=true))
        check wind.failures.len==0
        check wind.teamSubsteps==uint64(10800*4)

  var base64,base32,wind64,wind32:Df1Result
  precisionScene(float64,base64,wind64,GoldenF64)
  precisionScene(float32,base32,wind32,GoldenF32)

  suite "DF-1 scene cross precision":
    test "G17 f32 and f64 samples":
      for pair in 0..1:
        let d=if pair==0:df1CrossPrecision(base64,base32) else:df1CrossPrecision(wind64,wind32)
        for j in 0..1:
          check d[j].airspeed<=2
          check d[j].altitude<=10
          echo &"G17 pair {pair} aircraft {j}: airspeed RMS {d[j].airspeed:.6f} m/s; altitude RMS {d[j].altitude:.6f} m"

  if getEnv("DF1_EXTENDED")=="1":
    suite "DF-1 extended scene":
      test "G17 rate variants and energy refinement":
        let a=record(runDf1Scene[float64](parallel=true,hz=30,substeps=8))
        let b=record(runDf1Scene[float64](parallel=true,hz=120,substeps=2))
        let c=record(runDf1Scene[float64](parallel=true,hz=60,substeps=8))
        check a.failures.len==0
        check b.failures.len==0
        check c.failures.len==0
        for j in 0..1:
          let coarse=abs(base64.aircraft[j].closure.physicalResidualJ)
          let fine=abs(c.aircraft[j].closure.physicalResidualJ)
          check fine<coarse or fine<1000
