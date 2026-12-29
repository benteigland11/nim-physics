## Cycle 281 experimental exact Poisson stencil.
## Precompute one stencil byte per cell for a fixed mask. Keep the original
## neighbor accumulation order. This benchmark uses a closed, nonperiodic grid.
import std/[monotimes, times, json, algorithm, math]
import ../../cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib

type Stencil = object
  fluidBits: seq[uint8]
  diagonal: seq[uint8]
  interior: seq[bool]
  boundaryIndices: seq[array[6,int]]

proc prepare(g: GridDims; mask: seq[uint8]): Stencil =
  let n=g.cellCount()
  result.fluidBits=newSeq[uint8](n)
  result.diagonal=newSeq[uint8](n)
  result.interior=newSeq[bool](n)
  result.boundaryIndices=newSeq[array[6,int]](n)
  let ds=[(-1,0,0),(1,0,0),(0,-1,0),(0,1,0),(0,0,-1),(0,0,1)]
  for k in 0 ..< g.nz:
    for j in 0 ..< g.ny:
      for i in 0 ..< g.nx:
        let c=g.cellIndex(i,j,k)
        result.interior[c]=i>0 and j>0 and k>0 and i<g.nx-1 and j<g.ny-1 and k<g.nz-1
        for b in 0 ..< 6:
          let a=i+ds[b][0]
          let bb=j+ds[b][1]
          let cc=k+ds[b][2]
          result.boundaryIndices[c][b] = -1
          if a>=0 and bb>=0 and cc>=0 and a<g.nx and bb<g.ny and cc<g.nz:
            let nb=g.cellIndex(a,bb,cc)
            result.boundaryIndices[c][b]=nb
            if mask[nb]!=cellSolid: inc result.diagonal[c]
            if mask[nb]==cellFluid: result.fluidBits[c]=result.fluidBits[c] or (1'u8 shl b)

proc applyCached[T](g: GridDims; mask: openArray[uint8]; st: Stencil;
                    x: openArray[T]; y: var openArray[T]) =
  let sy=g.nx
  let sz=g.nx*g.ny
  for c in 0 ..< g.cellCount():
    if mask[c]!=cellFluid:
      y[c]=T(0)
      continue
    let bits=st.fluidBits[c]
    var s=T(0)
    if st.interior[c]:
      if bits==63'u8:
        s += x[c-1]
        s += x[c+1]
        s += x[c-sy]
        s += x[c+sy]
        s += x[c-sz]
        s += x[c+sz]
      else:
        if (bits and 1'u8)!=0: s += x[c-1]
        if (bits and 2'u8)!=0: s += x[c+1]
        if (bits and 4'u8)!=0: s += x[c-sy]
        if (bits and 8'u8)!=0: s += x[c+sy]
        if (bits and 16'u8)!=0: s += x[c-sz]
        if (bits and 32'u8)!=0: s += x[c+sz]
    else:
      for b in 0 ..< 6:
        if (bits and (1'u8 shl b))!=0:
          s += x[st.boundaryIndices[c][b]]
    y[c]=T(st.diagonal[c])*x[c]-s

proc bench[T](name: string) =
  let g=GridDims(nx:24,ny:48,nz:24)
  let n=g.cellCount()
  var mask=newSeq[uint8](n)
  var x=newSeq[T](n)
  var reference=newSeq[T](n)
  var candidate=newSeq[T](n)
  for i in 0 ..< n:
    mask[i]=cellFluid
    x[i]=T(sin(float(i)*0.013)+float(i mod 7)*0.1)
    if i mod 97 == 0: mask[i]=cellSolid
    elif i mod 89 == 0: mask[i]=cellOpen
  let tp=getMonoTime()
  let st=prepare(g,mask)
  let prepareS=float(inNanoseconds(getMonoTime()-tp))/1e9
  applyPoisson(g,mask,x,reference)
  applyCached(g,mask,st,x,candidate)
  var mismatches=0
  for i in 0 ..< n:
    when T is float32:
      if cast[uint32](reference[i])!=cast[uint32](candidate[i]): inc mismatches
    else:
      if cast[uint64](reference[i])!=cast[uint64](candidate[i]): inc mismatches
  doAssert mismatches==0
  var a,b:seq[float]
  var checksum=0.0
  for round in 0 ..< 7:
    for which in (if round mod 2==0: [0,1] else: [1,0]):
      let t=getMonoTime()
      for rep in 0 ..< 100:
        x[rep]=x[rep]+T(0.001)
        if which==0: applyPoisson(g,mask,x,reference)
        else: applyCached(g,mask,st,x,candidate)
      let sec=float(inNanoseconds(getMonoTime()-t))/1e9
      if which==0:
        a.add sec
        checksum+=float(reference[n div 2])
      else:
        b.add sec
        checksum+=float(candidate[n div 2])
  sort(a);sort(b)
  echo $(%*{"precision":name,"cells":n,"iterations_per_round":100,
    "mismatches":mismatches,"prepare_s":prepareS,
    "baseline_median_s":a[3],"candidate_median_s":b[3],
    "speedup":a[3]/b[3],"baseline_s":a,"candidate_s":b,"checksum":checksum})

bench[float64]("float64")
bench[float32]("float32")
