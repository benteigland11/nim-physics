import std/math
import ../src/finite_check_lib

var values = [0.0, 1.5, -2.0]
echo "first bad: ", firstBad(values)
values[1] = NaN
echo "first bad after replacement: ", firstBad(values)
echo "within 2.0: ", withinBound(-2.0, 2.0)
echo "within 1.0: ", withinBound(-2.0, 1.0)
echo "NaN within 2.0: ", withinBound(values[1], 2.0)
