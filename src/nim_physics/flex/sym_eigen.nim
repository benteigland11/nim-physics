## Generalized symmetric eigensolver for modal reduction (Slice 88).
## Precomputation is always float64; the requested scalar type receives one cast.
import ../math/scalar
from cg/universal_sym_eigen_nim/src/sym_eigen_lib as cgEigen import nil

export cgEigen

proc solveSymEigen*(T: typedesc[SomeFloat]; k, m: openArray[float64]; n: int; count = 0;
                    factor: cgEigen.CholeskyFactorizer = nil): cgEigen.EigenResult[T] =
  let e = cgEigen.solveGeneralizedEigen[float64](k, m, n, count,
    if factor == nil: cgEigen.CholeskyFactorizer(cgEigen.factorDenseCholesky[float64]) else: factor)
  result.n = e.n
  result.count = e.count
  result.values = newSeq[T](e.values.len)
  result.vectors = newSeq[T](e.vectors.len)
  for i in 0 ..< e.values.len: result.values[i] = T(e.values[i])
  for i in 0 ..< e.vectors.len: result.vectors[i] = T(e.vectors[i])
