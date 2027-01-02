## One- and two-dimensional interpolation on nonuniform axes.
import ./flight_types
import cg/universal_multilinear_table_nim/src/multilinear_table_lib as grid

type
  TableStatus* = grid.GridStatus
  FlightTable*[T] = grid.GridTable[T]
  TableValue*[T] = grid.GridValue[T]

export TableStatus

func gridPolicy(policy: BoundaryPolicy): grid.GridBoundary {.inline.} =
  if policy == bpStrict: gbStrict else: gbClamp

func validateFlightTable*[T: SomeFloat](t: FlightTable[T]) {.inline.} =
  validateGridAs[T, FlightError](t)

func initFlightTable1*[T: SomeFloat](x, values: openArray[T]): FlightTable[T] {.inline.} =
  initGridTable1As[T, FlightError](x, values)

func initFlightTable2*[T: SomeFloat](x, y, values: openArray[T]): FlightTable[T] {.inline.} =
  initGridTable2As[T, FlightError](x, y, values)

func lookupTable*[T: SomeFloat](t: FlightTable[T]; x: T;
    policy: BoundaryPolicy = bpClampFlag): TableValue[T] {.inline.} =
  lookupGridAs[T, FlightError](t, x, gridPolicy(policy))

func lookupTable*[T: SomeFloat](t: FlightTable[T]; x, y: T;
    policy: BoundaryPolicy = bpClampFlag): TableValue[T] {.inline.} =
  lookupGridAs[T, FlightError](t, x, y, gridPolicy(policy))

export grid.GridStatus
