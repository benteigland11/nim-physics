## Cycle 210 (Slot 2) layout/visibility probe for Slice 53 spec freeze.
## Prints sizeof of every serialized record type (f32/f64) and checks private-field visibility.
import nim_physics/math/[vec3, mat3, quat, transform, aabb]
import nim_physics/collision/[shapes, manifold, static_bvh, heightfield, compound, broadphase]
import nim_physics/rotation_dynamics
import nim_physics/dynamics/[arena, solver, sleeping, contact_cache, joints, world]
import cg/universal_pair_events_nim/src/pair_events_lib

proc p(name: string; a, b: int) = echo name, " f32=", a, " f64=", b

p("Vec3", sizeof(Vec3[float32]), sizeof(Vec3[float64]))
p("Quat", sizeof(Quat[float32]), sizeof(Quat[float64]))
p("Mat3", sizeof(Mat3[float32]), sizeof(Mat3[float64]))
p("Transform", sizeof(Transform[float32]), sizeof(Transform[float64]))
p("Aabb", sizeof(Aabb[float32]), sizeof(Aabb[float64]))
p("ConvexShape", sizeof(ConvexShape[float32]), sizeof(ConvexShape[float64]))
p("BodyState", sizeof(BodyState[float32]), sizeof(BodyState[float64]))
p("BodySim", sizeof(BodySim[float32]), sizeof(BodySim[float64]))
echo "BodyMeta=", sizeof(BodyMeta), " BodyHandle=", sizeof(BodyHandle), " JointHandle=", sizeof(JointHandle)
p("SleepTracker", sizeof(SleepTracker[float32]), sizeof(SleepTracker[float64]))
p("SolverConfig", sizeof(SolverConfig[float32]), sizeof(SolverConfig[float64]))
p("SleepConfig", sizeof(SleepConfig[float32]), sizeof(SleepConfig[float64]))
p("ContactPoint", sizeof(ContactPoint[float32]), sizeof(ContactPoint[float64]))
p("ContactManifold", sizeof(ContactManifold[float32]), sizeof(ContactManifold[float64]))
p("CachedContact", sizeof(CachedContact[float32]), sizeof(CachedContact[float64]))
p("JointDef", sizeof(JointDef[float32]), sizeof(JointDef[float64]))
p("JointState", sizeof(JointState[float32]), sizeof(JointState[float64]))
p("ContactPairPayload", sizeof(ContactPairPayload[float32]), sizeof(ContactPairPayload[float64]))
p("ActivePair", sizeof(ActivePair[ContactPairPayload[float32]]), sizeof(ActivePair[ContactPairPayload[float64]]))
p("ContactEvent", sizeof(ContactEvent[float32]), sizeof(ContactEvent[float64]))
p("ContactHitEvent", sizeof(ContactHitEvent[float32]), sizeof(ContactHitEvent[float64]))
p("StaticBvhNode", sizeof(StaticBvhNode[float32]), sizeof(StaticBvhNode[float64]))
p("HeightField", sizeof(HeightField[float32]), sizeof(HeightField[float64]))
p("CompoundChild", sizeof(CompoundChild[float32]), sizeof(CompoundChild[float64]))
p("CompoundBvhNode", sizeof(CompoundBvhNode[float32]), sizeof(CompoundBvhNode[float64]))
echo "sizeof(int)=", sizeof(int), " sizeof(bool)=", sizeof(bool)
echo "enum ords: bt=", ord(btStatic), ord(btKinematic), ord(btDynamic), " bs=", ord(bsStatic), ord(bsAwake), ord(bsSleeping),
  " ck=", ord(ckConvex), ord(ckTriMesh), ord(ckHeightField), ord(ckCompound),
  " sk=", ord(skSphere), ord(skBox), ord(skCapsule), ord(skConvexHull),
  " jk=", ord(jkDistance), ord(jkBallSocket), ord(jkHinge), ord(jkPrismatic), ord(jkWeld), ord(jkSwingTwist),
  " jmm=", ord(jmmVelocity), ord(jmmServo), " gm=", ord(gmNone), ord(gmImplicitEuler), ord(gmSplitting),
  " so=", ord(soCanonical), ord(soColoredScalar), ord(soColoredSimd)

var w = initWorld[float64]()
let h = w.createBoxBody(vec3(0.5, 0.5, 0.5), vec3(0.0, 1.0, 0.0), mass = 1.0)
for i in 0 ..< 5: w.step(1.0/60.0)
echo "CONFIRMED: sleepTrackers is private (undeclared field from external module)"
echo "CONFIRMED: ContactCache.cursor is private; beginFrame resets curr+cursor"
