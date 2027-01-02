## Interpolate a small nonuniform calibration table.
import multilinear_table_lib

let curve = initGridTable1[float64]([0.0, 1.0, 4.0], [10.0, 20.0, 50.0])
echo curve.lookupGrid(2.5)

let grid = initGridTable2[float32]([0'f32, 2'f32], [0'f32, 3'f32], [1'f32, 4'f32, 3'f32, 6'f32])
doAssert grid.lookupGrid(1'f32, 1.5'f32).value == 3.5'f32
echo grid.lookupGrid(5'f32, 1.5'f32, gbStrict)
