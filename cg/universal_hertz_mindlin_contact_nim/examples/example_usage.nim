## Example: drop a sphere on a rigid plate and report contact time and rebound.
import std/[math, strformat]
import ../src/hertz_mindlin_contact_lib

let youngs = 63e9
let poisson = 0.23
let radius = 0.0025
let mass = 2500.0 * 4.0 / 3.0 * PI * radius * radius * radius
let eStar = effectiveModulus(youngs, poisson, 0.0, 0.0)
let kh = hertzStiffness(eStar, radius)
let alpha = alphaForRestitution(0.9)
let speed = 1.0
let tc = contactDuration(eStar, radius, mass, speed)
let h = demTimestep(tc, 2000)
var d = 0.0
var v = speed
var t = 0.0
var a = 0.0
while true:
  v += 0.5 * h * a
  d += h * v
  a = -normalForce(kh, alpha, mass, d, v) / mass
  v += 0.5 * h * a
  t += h
  if d <= 0.0 and t > h: break
echo &"closed-form contact time {tc:.4e} s, simulated {t:.4e} s, restitution {-v / speed:.4f} (target 0.9)"

var cache: AlphaCache
let first = cachedAlphaForRestitution(cache, 0.9)
let second = cachedAlphaForRestitution(cache, 0.9)
echo "cached alpha: ", first, ", ", second, "; hits=", alphaCacheHits(cache),
  " misses=", alphaCacheMisses(cache)
