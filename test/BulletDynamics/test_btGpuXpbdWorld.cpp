#include "BulletDynamics/Dynamics/btActionInterface.h"
#include "BulletSoftBody/btDeformableMultiBodyDynamicsWorld.h"
#include "BulletSoftBody/btDeformableMultiBodyConstraintSolver.h"
#include "BulletSoftBody/btDeformableBodySolver.h"
#include "BulletSoftBody/btDeformableContactProjection.h"
#include "BulletSoftBody/btDeformableLinearElasticityForce.h"
#include "BulletSoftBody/btDeformableNodalForce.h"
#include "BulletSoftBody/btDeformableMousePickingForce.h"
#include "BulletSoftBody/btSoftBodyRigidBodyCollisionConfiguration.h"
#include "BulletCollision/BroadphaseCollision/btDbvtBroadphase.h"
#include "BulletCollision/CollisionDispatch/btCollisionDispatcher.h"
#include "BulletCollision/CollisionShapes/btTriangleMesh.h"
#include "BulletCollision/CollisionShapes/btBvhTriangleMeshShape.h"
#include "BulletCollision/Gimpact/btGImpactShape.h"
#include "BulletCollision/Gimpact/btGImpactCollisionAlgorithm.h"
#include "BulletCollision/CollisionShapes/btBoxShape.h"
#include "BulletDynamics/ConstraintSolver/btGeneric6DofSpring2Constraint.h"
#include <cstdio>
#include <cmath>
#include <cstdlib>
static int failures=0;
static void require(bool value,const char* message)
{
    if(!value) { std::fprintf(stderr,"FAIL: %s\n",message);++failures; }
}

struct MappedBody:btSoftBody
{
    std::vector<btVertexToTetraMapping> mapping;
    using btSoftBody::btSoftBody;
    const std::vector<btVertexToTetraMapping>* getCollisionShapeVertexToSimTetra() const override
    { return mapping.empty()?nullptr:&mapping; }
};

static void testWorld(btScalar metersPerUnit,bool mapped=false,bool disparateMass=false,btScalar maxMassRatio=50,bool translated=false)
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;
    btCollisionDispatcher dispatcher(&configuration);
    btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;
    btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,metersPerUnit,2,8,maxMassRatio);
    world.setGravity(btVector3(0,0,0));
    const btScalar size=btScalar(.01)/metersPerUnit;
    btVector3 positions[]={btVector3(0,0,0),btVector3(size,0,0),btVector3(0,size,0),btVector3(0,0,size)};
    const btVector3 translation=translated?btVector3(.4,-.776,.711)/metersPerUnit:btVector3(0,0,0);
    for(auto& p:positions) p+=translation;
    btScalar masses[]={1,1,1,1};
    if(disparateMass) masses[3]=.001;
    btTriangleMesh collisionMesh;
    MappedBody body(&world.getWorldInfo(),4,positions,masses);
    body.appendTetra(0,1,2,3);
    body.initializeDmInverse();body.setFriction(0);body.m_cfg.collisions=0;
    const btScalar surfaceOffset=mapped?btScalar(.00002)/metersPerUnit:0;
    if(mapped)
    {
        const int faces[][3]={{0,2,1},{0,1,3},{0,3,2},{1,2,3}};
        const btVector3 offset(0,0,surfaceOffset);
        for(const auto& face:faces) collisionMesh.addTriangle(positions[face[0]]-offset,positions[face[1]]-offset,positions[face[2]]-offset);
        auto* collisionShape=new btGImpactMeshShape(&collisionMesh);collisionShape->updateBound();
        auto* part=collisionShape->getMeshPart(0);part->lockChildShapes();
        const auto* manager=part->getTrimeshPrimitiveManager();
        for(unsigned i=0;i<manager->get_vertex_count();++i)
        {
            btVector3 point;manager->get_vertex(i,point,false);
            const auto p=(point-translation)/size;
            body.mapping.push_back({0,btVector4(1-p.x()-p.y()-p.z(),p.x(),p.y(),p.z()),btVector4(0,0,0,0)});
        }
        part->unlockChildShapes();
        delete body.getCollisionShape();body.setCollisionShape(collisionShape);
    }
    world.addSoftBody(&body);
    btDeformableLinearElasticityForce material(1000,1000,0,0);
    world.addForce(&body,&material);
    btAlignedObjectArray<int> selected;for(int i=0;i<4;++i) selected.push_back(i);
    btDeformableNodalForce force(&body,selected,btVector3(btScalar(4)/metersPerUnit,0,0));
    world.addForce(&force);
    std::vector<int> initializationProgress;
    world.setGpuXpbdTgsGraphProgressCallback(&initializationProgress,[](void* user,int progress)
    {
        static_cast<std::vector<int>*>(user)->push_back(progress);
    });
    const btScalar dt=.001;
    require(world.stepSimulation(dt,0)==1,"world completes a forced GPU step");
    require(initializationProgress==std::vector<int>({50,100}),"first world initialization reports one progress interval");
    world.setGpuXpbdTgsGraphProgressCallback(nullptr,nullptr);
    if(world.hasDeformableStepFailed()) std::fprintf(stderr,"world error: %s\n",world.getGpuXpbdTgsError().c_str());
    require(!world.hasDeformableStepFailed(),"GPU step accepted");
    btVector3 mean(0,0,0);btScalar totalMass=0;
    for(int i=0;i<4;++i)
    {
        const btScalar effectiveMass=maxMassRatio>0?btMax(masses[i],btScalar(1)/maxMassRatio):masses[i];
        totalMass+=effectiveMass;mean+=body.m_nodes[i].m_v*metersPerUnit*effectiveMass;
    }
    mean/=totalMass;
    require(std::fabs(double(mean.x()-4*dt/totalMass))<2e-6,"nodal force transfers expected conditioned momentum in either unit system");
    require(std::fabs(double(body.m_nodes[3].m_im-1/masses[3]))<1e-6,"conditioning preserves the source nodal mass");
    require(std::fabs(double(mean.y()))<2e-6&&std::fabs(double(mean.z()))<2e-6,"material preserves transverse momentum");
    const btVector3 before=body.m_nodes[0].m_x;
    body.setFriction(-.5);
    require(world.stepSimulation(dt,0)==0,"unsupported input rejects step");
    require(world.hasDeformableStepFailed(),"rejection is visible to caller");
    require(body.m_nodes[0].m_x==before,"rejection preserves accepted position");
    body.setFriction(.5);
    require(world.stepSimulation(dt,0)==1&&!world.hasDeformableStepFailed(),"corrected input can resume");
    world.removeForce(&force);
    btTriangleMesh mesh;
    const btScalar width=10*size, plane=-surfaceOffset-btScalar(.00001)/metersPerUnit;
    mesh.addTriangle(btVector3(-width,-width,plane),btVector3(width,-width,plane),btVector3(width,width,plane));
    mesh.addTriangle(btVector3(-width,-width,plane),btVector3(width,width,plane),btVector3(-width,width,plane));
    btBvhTriangleMeshShape shape(&mesh,true);
    btCollisionObject ground;ground.setCollisionShape(&shape);ground.setCollisionFlags(btCollisionObject::CF_STATIC_OBJECT);
    ground.setWorldTransform(btTransform(btQuaternion::getIdentity(),translation));
    world.addCollisionObject(&ground);
    body.setCheckCollideWith(true);
    world.setGpuXpbdTgsImpulseReporting(true);
    for(int pass=0;pass<5;++pass)
    {
        const bool disabled=pass==1||pass==3;
        ground.setCollisionFlags(btCollisionObject::CF_STATIC_OBJECT|(pass==3?btCollisionObject::CF_NO_CONTACT_RESPONSE:0));
        body.setIgnoreCollisionCheck(&ground,pass==1);
        for(int i=0;i<4;++i)
        {
            body.m_nodes[i].m_x=positions[i];body.m_nodes[i].m_q=positions[i];
            body.m_nodes[i].m_v=btVector3(0,0,-btScalar(.1)/metersPerUnit);
        }
        require(world.stepSimulation(dt,0)==1&&!world.hasDeformableStepFailed(),"static mesh contact step accepted");
        if(world.hasDeformableStepFailed()) std::fprintf(stderr,"contact error: %s\n",world.getGpuXpbdTgsError().c_str());
        require(world.getGpuXpbdTgsImpulseError().empty(),"world impulse readback succeeds");
        const auto& reports=world.getGpuXpbdTgsContactImpulses();
        require(disabled?reports.empty():!reports.empty(),"world reports only solved response contacts");
        btScalar impulseZ=0;
        for(const auto& report:reports)
        {
            require((report.bodyA==&body&&report.bodyB==&ground)||(report.bodyB==&body&&report.bodyA==&ground),"reported world body identity");
            impulseZ+=(report.bodyA==&body?1:-1)*report.normal.z()*report.impulse;
        }
        if(!disparateMass)
        {
            btScalar momentumChange=0;
            for(int i=0;i<4;++i) momentumChange+=body.m_nodes[i].m_v.z()+btScalar(.1)/metersPerUnit;
            require(btFabs((impulseZ-momentumChange)*metersPerUnit)<1.e-4,"world impulse converted to scene units matches momentum change");
        }
        btScalar minimum=body.m_nodes[0].m_x.z();
        for(int i=1;i<4;++i) minimum=btMin(minimum,body.m_nodes[i].m_x.z());
        const double depth=double((minimum-translation.z()-surfaceOffset-plane)*metersPerUnit);
        require(disabled?depth<-.00005:depth>-.000002,disabled?"disabled pair permits crossing":"enabled/re-enabled pair stops at static mesh");
    }
    world.removeCollisionObject(&ground);
    body.setFriction(0);
    for(int pass=0;pass<3;++pass)
    {
        std::vector<btGpuXpbdTgsWorldTarget> targets;
        for(int i=0;i<4;++i) targets.push_back({&body,i,body.m_nodes[i].m_x+btVector3(size*.01,0,0)});
        require(world.setGpuXpbdTgsKinematicTargets(targets),"world accepts kinematic patch");
        if(pass==1)
        {
            auto invalid=targets;invalid.push_back(targets[0]);
            require(!world.setGpuXpbdTgsKinematicTargets(invalid),"duplicate target rejected without replacing patch");
        }
        require(world.stepSimulation(dt,0)==1&&!world.hasDeformableStepFailed(),"persistent kinematic patch step accepted");
        for(int i=0;i<4;++i)
        {
            require((body.m_nodes[i].m_x-targets[i].position).length()*metersPerUnit<1e-7,"GPU patch reaches requested endpoint");
            require(std::fabs(double(body.m_nodes[i].m_v.x()*metersPerUnit-.1))<2e-5,"GPU patch reports prescribed velocity");
        }
    }
    world.clearGpuXpbdTgsKinematicTargets(&body);
    require(world.stepSimulation(dt,0)==1&&!world.hasDeformableStepFailed(),"kinematic patch releases back to dynamics");
    mean.setZero();
    for(int i=0;i<4;++i)
    {
        const btScalar effectiveMass=maxMassRatio>0?btMax(masses[i],btScalar(1)/maxMassRatio):masses[i];
        mean+=body.m_nodes[i].m_v*metersPerUnit*effectiveMass;
    }
    require(std::fabs(double(mean.x()/totalMass-.1))<2e-5,"released patch retains physical momentum");
    for(int i=0;i<4;++i)
    {
        body.m_nodes[i].m_x=positions[i];body.m_nodes[i].m_q=positions[i];
        body.m_nodes[i].m_v=btVector3(btScalar(.01)/metersPerUnit,0,0);
    }
    require(world.setGpuXpbdTgsSettling(&body,btScalar(1)/metersPerUnit,1000),"world accepts body settling policy");
    require(world.stepSimulation(dt,0)==1&&!world.hasDeformableStepFailed(),"GPU settling step accepted");
    mean.setZero();
    for(int i=0;i<4;++i)
    {
        const btScalar effectiveMass=maxMassRatio>0?btMax(masses[i],btScalar(1)/maxMassRatio):masses[i];
        mean+=body.m_nodes[i].m_v*metersPerUnit*effectiveMass;
    }
    // Settling damps once per substep; the earlier forced steps may have raised the automatic substep count.
    const int settlingSubsteps=world.getGpuXpbdTgsSubstepsUsed();
    require(settlingSubsteps>=2,"automatic substeps never go below the configured count");
    require(std::fabs(double(mean.x()/totalMass)-.01*std::pow(1-1000*double(dt)/settlingSubsteps,settlingSubsteps))<2e-6,"GPU settling damps motion with correct units and substep count");
    require(world.setGpuXpbdTgsSettling(nullptr,0,0),"settling can be disabled");
    world.setGpuXpbdTgsSolver(false,metersPerUnit);
    require(body.m_tetraScratches.size()==body.m_tetras.size(),"disabling GPU restores CPU deformation storage");
    const auto& tetra=body.m_tetras[0];
    const btVector3 edge=body.m_nodes[1].m_x-body.m_nodes[0].m_x;
    require((tetra.m_F*btVector3(size,0,0)-edge).length()*metersPerUnit<1e-7,"CPU deformation cache matches accepted GPU pose on disable");
    world.setGpuXpbdTgsSolver(true,metersPerUnit,2,8,maxMassRatio);
    require(world.stepSimulation(dt,0)==1&&!world.hasDeformableStepFailed(),"GPU can restart from accepted pose after switching solvers");
    world.removeForce(&body,&material);world.removeSoftBody(&body);
}

static btVector3 firstForcedDisplacement(const btVector3& translation)
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;
    btCollisionDispatcher dispatcher(&configuration);
    btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;
    btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,.001,16,50);
    world.setGravity(btVector3(0,0,0));
    btVector3 positions[]={translation,translation+btVector3(1,0,0),translation+btVector3(0,1,0),translation+btVector3(0,0,1)};
    btScalar masses[]={.00025,.00025,.00025,.00025};
    btSoftBody body(&world.getWorldInfo(),4,positions,masses);
    body.appendTetra(0,1,2,3);body.initializeDmInverse();body.setFriction(0);body.m_cfg.collisions=0;
    world.addSoftBody(&body);
    btDeformableLinearElasticityForce material(1000,1000,0,0);
    world.addForce(&body,&material);
    btAlignedObjectArray<int> selected;for(int i=0;i<4;++i) selected.push_back(i);
    btDeformableNodalForce force(&body,selected,btVector3(0,10,0));
    world.addForce(&force);
    require(world.stepSimulation(.0002,0)==1&&!world.hasDeformableStepFailed(),"first small-force step accepted");
    btVector3 displacement(0,0,0);
    for(int i=0;i<4;++i) displacement+=(body.m_nodes[i].m_x-positions[i])/4;
    require(displacement.y()>.0001,"small force moves body on its first step at scene coordinates");
    world.removeForce(&force);world.removeForce(&body,&material);world.removeSoftBody(&body);
    return displacement;
}

static void testMousePicking(btScalar metersPerUnit,bool facePicking)
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;
    btCollisionDispatcher dispatcher(&configuration);btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,metersPerUnit,4,8);world.setGravity(btVector3(0,0,0));
    btVector3 origin=btVector3(.4,-.776,.711)/metersPerUnit;
    btScalar size=.01/metersPerUnit;
    btVector3 positions[]={origin,origin+btVector3(size,0,0),origin+btVector3(0,size,0),origin+btVector3(0,0,size)};
    btScalar masses[]={.00025,.00025,.00025,.00025};
    btSoftBody body(&world.getWorldInfo(),4,positions,masses);
    body.appendTetra(0,1,2,3);body.appendFace(0,1,2);body.initializeDmInverse();body.setFriction(0);body.m_cfg.collisions=0;
    world.addSoftBody(&body);
    btDeformableLinearElasticityForce material(1000,1000,0,0);world.addForce(&body,&material);
    btTransform target(btQuaternion::getIdentity(),origin);
    btDeformableMousePickingForce mouse(10,0,facePicking?&body.m_faces[0]:nullptr,
        facePicking?nullptr:&body.m_tetras[0],nullptr,target,.001/metersPerUnit);
    mouse.addSoftBody(&body);world.addForce(&mouse);
    target.setOrigin(origin+btVector3(.1/metersPerUnit,0,0));mouse.setMouseTransform(target);
    for(int i=0;i<10;++i)
        require(world.stepSimulation(.001,0)==1&&!world.hasDeformableStepFailed(),"mouse picking step accepted");
    btVector3 mean(0,0,0);
    for(int i=0;i<4;++i) mean+=body.m_nodes[i].m_v*metersPerUnit/4;
    const btScalar expected=facePicking?.03:.04;
    require(std::fabs(double(mean.x()-expected))<2.e-4,"face/tetra picking respects force cap and scene units");
    world.removeForce(&mouse);
    require(world.stepSimulation(.001,0)==1&&!world.hasDeformableStepFailed(),"mouse release step accepted");
    btVector3 released(0,0,0);
    for(int i=0;i<4;++i) released+=body.m_nodes[i].m_v*metersPerUnit/4;
    require((released-mean).length()<2.e-5,"removing mouse force preserves body momentum");
    world.removeForce(&body,&material);world.removeSoftBody(&body);
}

static void testRefinedBoundary()
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;btCollisionDispatcher dispatcher(&configuration);
    btDbvtBroadphase broadphase;btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,.001,2,8,50);world.setGravity(btVector3(0,0,0));
    btVector3 positions[]={{-10,-10,.01},{10,-10,.01},{0,0,10.01},{0,10,.01},{0,0,.01}};
    btScalar masses[]={1,1,1,1,1};btTriangleMesh mesh;
    MappedBody body(&world.getWorldInfo(),5,positions,masses);
    int tets[][4]={{0,1,4,2},{1,3,4,2},{3,0,4,2}};
    for(auto& t:tets)
    {
        if((positions[t[1]]-positions[t[0]]).cross(positions[t[2]]-positions[t[0]]).dot(positions[t[3]]-positions[t[0]])<0)
            std::swap(t[0],t[1]);
        body.appendTetra(t[0],t[1],t[2],t[3]);
    }
    body.initializeDmInverse();body.m_cfg.collisions=0;body.setFriction(0);
    mesh.addTriangle(positions[0],positions[3],positions[1]);
    auto* shape=new btGImpactMeshShape(&mesh);shape->updateBound();
    auto* part=shape->getMeshPart(0);part->lockChildShapes();const auto* manager=part->getTrimeshPrimitiveManager();
    for(unsigned i=0;i<manager->get_vertex_count();++i)
    {
        btVector3 p;manager->get_vertex(i,p,false);int id=0;while(id<5&&(positions[id]-p).length2()>1.e-10) ++id;
        bool found=false;
        for(int t=0;t<3&&!found;++t) for(int j=0;j<4;++j) if(tets[t][j]==id)
        { btVector4 weights(0,0,0,0);weights[j]=1;body.mapping.push_back({unsigned(t),weights,btVector4(0,0,0,0)});found=true;break; }
    }
    part->unlockChildShapes();delete body.getCollisionShape();body.setCollisionShape(shape);world.addSoftBody(&body);
    btDeformableLinearElasticityForce material(1,1,0,0);world.addForce(&body,&material);
    btTriangleMesh floor;floor.addTriangle(btVector3(-100,-100,0),btVector3(100,-100,0),btVector3(0,100,0));
    btBvhTriangleMeshShape floorShape(&floor,true);btCollisionObject obstacle;obstacle.setCollisionShape(&floorShape);
    obstacle.setCollisionFlags(btCollisionObject::CF_STATIC_OBJECT);world.addCollisionObject(&obstacle);
    body.m_nodes[4].m_v=btVector3(0,0,-100);
    require(world.stepSimulation(.001,0)==1&&!world.hasDeformableStepFailed(),"refined boundary step accepted");
    require(body.m_nodes[4].m_x.z()>-.002,"a boundary node inside a coarse collision face cannot fall through the floor");
    world.removeCollisionObject(&obstacle);world.removeForce(&body,&material);world.removeSoftBody(&body);
}
static void testRigidWorld(btScalar metersPerUnit)
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;btCollisionDispatcher dispatcher(&configuration);btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,metersPerUnit,2,20,0);world.setGravity(btVector3(0,0,0));
    const btScalar unit=btScalar(.001)/metersPerUnit;
    btBoxShape shape(btVector3(1,1,1)*unit);btVector3 inertia;shape.calculateLocalInertia(2,inertia);
    btRigidBody body(2,nullptr,&shape,inertia);world.addRigidBody(&body);
    body.applyCentralForce(btVector3(4,0,0)*unit);body.applyTorque(btVector3(0,0,2)*unit*unit);
    world.stepSimulation(.1,0);
    require(!world.hasDeformableStepFailed(),world.getGpuXpbdTgsError().c_str());
    require(btFabs(body.getLinearVelocity().x()/unit-.2)<1.e-7,"world rigid force integration and length units");
    require(btFabs(body.getAngularVelocity().z()-btScalar(.2)*unit*unit/inertia.z())<1.e-7,"world rigid torque and inertia units");
    const auto velocity=body.getLinearVelocity();world.stepSimulation(.1,0);
    require(!world.hasDeformableStepFailed(),"world rigid cached second step");
    require((body.getLinearVelocity()-velocity).length()<1.e-7,"world clears transient rigid force");
    world.setGravity(btVector3(0,-10,0)*unit);world.stepSimulation(.01,0);
    require(!world.hasDeformableStepFailed()&&btFabs(body.getLinearVelocity().y()/unit+.1)<1.e-7,"world applies rigid gravity exactly once");
    world.setGravity(btVector3(0,0,0));
    world.removeRigidBody(&body);
    // Convex rigid geometry must actually collide, rather than merely integrate.
    btBoxShape groundShape(btVector3(10,.5,10)*unit);btRigidBody ground(0,nullptr,&groundShape);
    btTransform groundPose;groundPose.setIdentity();groundPose.setOrigin(btVector3(0,-.5,0)*unit);ground.setWorldTransform(groundPose);
    world.addRigidBody(&ground);body.setWorldTransform(btTransform(btQuaternion::getIdentity(),btVector3(0,1.001,0)*unit));
    body.setLinearVelocity(btVector3(0,-1,0)*unit);body.setAngularVelocity(btVector3(0,0,0));world.addRigidBody(&body);
    for(int i=0;i<10;++i) {world.stepSimulation(.005,0);require(!world.hasDeformableStepFailed(),"world rigid ground step");}
    require(body.getWorldTransform().getOrigin().y()/unit>.99,"world convex rigid ground penetration");
    ground.setCollisionFlags(btCollisionObject::CF_KINEMATIC_OBJECT);ground.setActivationState(DISABLE_DEACTIVATION);
    ground.setInterpolationWorldTransform(ground.getWorldTransform());
    auto movingGround=ground.getWorldTransform();movingGround.getOrigin().setY(movingGround.getOrigin().y()+btScalar(.01)*unit);
    ground.setWorldTransform(movingGround);world.stepSimulation(.01,0);
    require(!world.hasDeformableStepFailed(),"kinematic rigid contact step");
    require(body.getLinearVelocity().y()/unit>.5,"kinematic rigid contact transfers normal velocity");
    world.removeRigidBody(&body);world.removeRigidBody(&ground);
}

static void testSolverSwitchAnchorFreezes()
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;btCollisionDispatcher dispatcher(&configuration);btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    btVector3 positions[]={btVector3(0,0,0),btVector3(1,0,0)};
    btScalar masses[]={1,1};MappedBody soft(&world.getWorldInfo(),2,positions,masses);world.addSoftBody(&soft);
    btBoxShape shape(btVector3(1,1,1));btRigidBody rigid(1,nullptr,&shape,btVector3(1,1,1));world.addRigidBody(&rigid);
    soft.appendDeformableAnchor(0,&rigid,1);
    soft.appendDeformableAnchor(0,&rigid,2);
    soft.appendDeformableAnchor(1,&rigid,3);
    soft.m_nodes[1].m_frozen=1; // Explicitly fixed independently of the anchors.
    btDeformableContactProjection projection(world.getSoftBodyArray());
    rigid.forceActivationState(ISLAND_SLEEPING);
    projection.reinitialize(true);projection.setConstraints(world.getSolverInfo());
    require(soft.m_nodes[0].m_frozen==2&&soft.m_nodes[1].m_frozen==2,"CPU sleeping anchors contribute freeze counts");
    for(int cycle=0;cycle<2;++cycle)
    {
        world.setGpuXpbdTgsSolver(true,.001,2,20,0);
        require(soft.m_nodes[0].m_frozen==0,"GPU transition releases all CPU anchor freezes on shared node");
        require(soft.m_nodes[1].m_frozen==1,"GPU transition preserves explicit node freeze");
        for(int a=0;a<soft.m_deformableAnchors.size();++a)
            require(soft.m_deformableAnchors[a].m_freezeContribution==0,"GPU transition clears anchor freeze ownership");
        world.setGpuXpbdTgsSolver(true,.001,2,20,0);
        require(soft.m_nodes[1].m_frozen==1,"repeated GPU selection preserves explicit freeze");
        world.setGpuXpbdTgsSolver(false,.001,2,20,0);
        projection.reinitialize(true);projection.setConstraints(world.getSolverInfo());
        require(soft.m_nodes[0].m_frozen==2&&soft.m_nodes[1].m_frozen==2,"returning to CPU restores sleeping anchor freezes");
    }
    world.removeSoftBody(&soft);world.removeRigidBody(&rigid);
}

static void testAnchoredWorld(btScalar metersPerUnit)
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;btCollisionDispatcher dispatcher(&configuration);btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,metersPerUnit,2,20,0);world.setGravity(btVector3(0,0,0));
    const btScalar unit=btScalar(.001)/metersPerUnit;
    btVector3 positions[]={btVector3(0,0,0),btVector3(unit,0,0),btVector3(0,unit,0),btVector3(0,0,unit)};
    btScalar masses[]={1,1,1,1};MappedBody soft(&world.getWorldInfo(),4,positions,masses);
    soft.appendTetra(0,1,2,3);soft.initializeDmInverse();soft.m_cfg.collisions=0;world.addSoftBody(&soft);
    btDeformableLinearElasticityForce material(1000,1000,0,0);world.addForce(&soft,&material);
    btBoxShape shape(btVector3(unit,unit,unit));btVector3 inertia;shape.calculateLocalInertia(2,inertia);
    btRigidBody rigid(2,nullptr,&shape,inertia);world.addRigidBody(&rigid);
    soft.setIgnoreCollisionCheck(&rigid,true);rigid.setIgnoreCollisionCheck(&soft,true);
    soft.appendDeformableAnchor(0,&rigid,1);
    for(int i=0;i<5;++i)
    {
        rigid.applyCentralForce(btVector3(4*unit,0,0));world.stepSimulation(.001,0);
        require(!world.hasDeformableStepFailed(),"world coupled anchor step");
        btVector3 momentum=rigid.getLinearVelocity()*2;
        for(int n=0;n<4;++n) momentum+=soft.m_nodes[n].m_v;
        require((momentum/unit-btVector3(.004*(i+1),0,0)).length()<1.e-7,"world anchor conserves coupled momentum in both units");
        require((soft.m_nodes[0].m_x-rigid.getWorldTransform().getOrigin()).length()/unit<1.e-7,"world anchor remains attached");
    }
    rigid.setCollisionFlags(btCollisionObject::CF_KINEMATIC_OBJECT);rigid.setActivationState(DISABLE_DEACTIVATION);
    auto target=rigid.getWorldTransform();target.getOrigin().setX(target.getOrigin().x()+btScalar(.01)*unit);rigid.setWorldTransform(target);
    world.stepSimulation(.01,0);
    require(!world.hasDeformableStepFailed(),"kinematic soft anchor step");
    require((soft.m_nodes[0].m_x-target.getOrigin()).length()/unit<1.e-6,"kinematic soft anchor follows prescribed target");
    soft.removeDeformableAnchorByUserIndex(1);
    world.stepSimulation(.001,0);require(!world.hasDeformableStepFailed(),"world anchor removal while GPU state is cached");
    world.removeRigidBody(&rigid);
    world.stepSimulation(.001,0);require(!world.hasDeformableStepFailed(),"world rigid removal while soft body remains");
    auto held=soft.m_nodes[0].m_x;soft.setCollisionFlags(soft.getCollisionFlags()|btCollisionObject::CF_STATIC_OBJECT);
    world.stepSimulation(.001,0);
    require(!world.hasDeformableStepFailed()&&(soft.m_nodes[0].m_x-held).length()/unit<1.e-10,"static soft flag from host callbacks freezes GPU nodes");
    world.removeForce(&soft,&material);world.removeSoftBody(&soft);
}

// Many anchors on one rigid are solved as a block; under load they must hold like the colored sweep.
static void testRigidAnchorGroup(btScalar metersPerUnit)
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;btCollisionDispatcher dispatcher(&configuration);btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,metersPerUnit,2,20,0);
    const btScalar unit=btScalar(.001)/metersPerUnit;
    world.setGravity(btVector3(0,-10,0)/metersPerUnit);
    // One pinned tetrahedron per anchor, its free apex on a 4x4 grid with 2 mm spacing.
    constexpr int side=4,anchorCount=side*side;
    std::vector<btVector3> positions;std::vector<btScalar> masses;
    for(int k=0;k<anchorCount;++k)
    {
        const btVector3 apex(btScalar(2*(k%side))*unit,0,btScalar(2*(k/side))*unit);
        positions.push_back(apex+btVector3(-.5,1,-.5)*unit);positions.push_back(apex+btVector3(.5,1,-.5)*unit);
        positions.push_back(apex+btVector3(0,1,.5)*unit);positions.push_back(apex);
        for(int j=0;j<4;++j) masses.push_back(btScalar(.0001));
    }
    btSoftBody soft(&world.getWorldInfo(),int(positions.size()),positions.data(),masses.data());
    for(int k=0;k<anchorCount;++k) soft.appendTetra(4*k,4*k+1,4*k+2,4*k+3);
    soft.initializeDmInverse();soft.m_cfg.collisions=0;
    for(int k=0;k<anchorCount;++k) for(int j=0;j<3;++j) soft.m_nodes[4*k+j].m_frozen=1;
    world.addSoftBody(&soft);
    btDeformableLinearElasticityForce material(btScalar(2.e4)*metersPerUnit,btScalar(2.e4)*metersPerUnit,0,0);world.addForce(&soft,&material);
    // The centre of mass sits off the anchor centroid, so the load also tilts the links.
    const btScalar mass=.05;btBoxShape shape(btVector3(4,.5,4)*unit);btVector3 inertia;shape.calculateLocalInertia(mass,inertia);
    btRigidBody rigid(mass,nullptr,&shape,inertia);
    rigid.setWorldTransform(btTransform(btQuaternion::getIdentity(),btVector3(4,-1,3)*unit));rigid.setActivationState(DISABLE_DEACTIVATION);
    world.addRigidBody(&rigid);
    soft.setIgnoreCollisionCheck(&rigid,true);rigid.setIgnoreCollisionCheck(&soft,true);
    for(int k=0;k<anchorCount;++k) soft.appendDeformableAnchor(4*k+3,&rigid,k);
    const btVector3 start=rigid.getWorldTransform().getOrigin();
    const auto residual=[&]
    {
        btScalar worst=0;
        for(int a=0;a<soft.m_deformableAnchors.size();++a)
        {
            const auto& anchor=soft.m_deformableAnchors[a];
            worst=btMax(worst,(anchor.m_node->m_x-anchor.m_cti.m_colObj->getWorldTransform()*anchor.m_local).length()/unit);
        }
        return worst;
    };
    btScalar worst=0;
    for(int step=1;step<=400;++step)
    {
        require(world.stepSimulation(.001,0)==1&&!world.hasDeformableStepFailed(),"rigid anchor group step accepted");
        if(world.hasDeformableStepFailed()) {std::fprintf(stderr,"rigid anchor group error: %s\n",world.getGpuXpbdTgsError().c_str());break;}
        worst=btMax(worst,residual());
        if(step==50||step==200||step==400)
        {
            const btVector3 drop=(rigid.getWorldTransform().getOrigin()-start)/unit;
            std::printf("rigid anchor group step %d: residual %g mm, offset (%.6f %.6f %.6f) mm, tilt %.6f rad, velocity %g mm/s\n",step,double(residual()),
                double(drop.x()),double(drop.y()),double(drop.z()),double(rigid.getWorldTransform().getRotation().getAngle()),double(rigid.getLinearVelocity().length()/unit));
        }
    }
    std::printf("rigid anchor group worst residual (mm): %g\n",double(worst));
    require(worst<1.e-4,"grouped rigid anchors stay attached under load");
    world.removeForce(&soft,&material);world.removeRigidBody(&rigid);world.removeSoftBody(&soft);
}

static btScalar softLinkResidual(const btDeformableSoftLink& link)
{
    btVector3 target=link.offset;
    if(link.tetraB<0) target+=link.bodyB->m_nodes[link.nodeB].m_x;
    else for(int j=0;j<4;++j) target+=link.bodyB->m_tetras[link.tetraB].m_n[j]->m_x*link.weightsB[j];
    return (link.bodyA->m_nodes[link.nodeA].m_x-target).length();
}

static void testSoftLinkedWorld(btScalar metersPerUnit)
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;btCollisionDispatcher dispatcher(&configuration);btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,metersPerUnit,4,20,0);world.setGravity(btVector3(0,0,0));
    const btScalar unit=btScalar(.001)/metersPerUnit;
    // B sits above A with a 0.2 mm gap; every link has a nonzero, partly extrapolated offset.
    btVector3 positionsA[]={btVector3(0,0,0),btVector3(unit,0,0),btVector3(0,unit,0),btVector3(0,0,unit)};
    btVector3 positionsB[4];for(int i=0;i<4;++i) positionsB[i]=positionsA[i]+btVector3(0,0,btScalar(1.2)*unit);
    btScalar masses[]={.001,.001,.001,.001};
    btSoftBody a(&world.getWorldInfo(),4,positionsA,masses),b(&world.getWorldInfo(),4,positionsB,masses);
    for(auto* soft:{&a,&b}) {soft->appendTetra(0,1,2,3);soft->initializeDmInverse();soft->m_cfg.collisions=0;world.addSoftBody(soft);}
    a.setIgnoreCollisionCheck(&b,true);b.setIgnoreCollisionCheck(&a,true);
    btDeformableLinearElasticityForce materialA(1.e5,1.e5,0,0),materialB(1.e5,1.e5,0,0);
    world.addForce(&a,&materialA);world.addForce(&b,&materialB);
    const std::vector<std::pair<int,int>> pairs={{0,0},{1,1},{2,2},{3,0}};
    require(world.appendDeformableSoftLinks(&a,&a,pairs,7)==-1,"soft link rejects a single body");
    require(world.appendDeformableSoftLinks(&a,&b,{{0,4}},7)==-1,"soft link rejects invalid node");
    require(world.appendDeformableSoftLinks(&a,&b,pairs,7)==4&&world.getDeformableSoftLinks().size()==4,"soft links created");
    for(const auto& link:world.getDeformableSoftLinks())
    {
        require(link.tetraB==0,"soft link embeds in the paired vertex's tetrahedron");
        require(softLinkResidual(link)/unit<1.e-12&&link.offset.length()/unit<1.e-12,"soft link keeps its creation offset exactly");
    }

    // A nodal force on B alone must drag A rigidly while conserving the pair's momentum.
    btAlignedObjectArray<int> selected;for(int i=0;i<4;++i) selected.push_back(i);
    btDeformableNodalForce pull(&b,selected,btVector3(0,4*unit,0));world.addForce(&pull);
    btScalar worst=0;
    for(int step=0;step<20;++step)
    {
        require(world.stepSimulation(.001,0)==1&&!world.hasDeformableStepFailed(),"soft-linked step accepted");
        if(world.hasDeformableStepFailed()) {std::fprintf(stderr,"soft link error: %s\n",world.getGpuXpbdTgsError().c_str());break;}
        for(const auto& link:world.getDeformableSoftLinks()) worst=btMax(worst,softLinkResidual(link)/unit);
        btVector3 momentum(0,0,0);for(int n=0;n<4;++n) momentum+=(a.m_nodes[n].m_v+b.m_nodes[n].m_v)*masses[n];
        require((momentum/unit-btVector3(0,.004*(step+1),0)).length()<1.e-6,"soft links conserve coupled momentum");
    }
    std::printf("soft link residual under load (mm): %g\n",double(worst));
    require(worst<1.e-5,"soft links hold as rigidly as rigid anchors");
    btScalar slowest=SIMD_INFINITY;for(int n=0;n<4;++n) slowest=btMin(slowest,a.m_nodes[n].m_v.y());
    require(slowest>0,"every node of the unloaded body follows the pull");
    world.removeForce(&pull);

    // A spinning pair: offsets must rotate with the bodies instead of resisting the rotation in world space.
    // The spin axis is not principal, so the pair also precesses; B's orientation is measured from an edge frame.
    const btVector3 centre=(positionsA[0]+positionsB[3])/2,omega(0,0,2);
    for(int n=0;n<4;++n)
    {
        a.m_nodes[n].m_x=a.m_nodes[n].m_q=positionsA[n];b.m_nodes[n].m_x=b.m_nodes[n].m_q=positionsB[n];
        a.m_nodes[n].m_v=omega.cross(positionsA[n]-centre);b.m_nodes[n].m_v=omega.cross(positionsB[n]-centre);
    }
    const auto frame=[](const btSoftBody& body)
    {
        const btVector3 u=(body.m_nodes[1].m_x-body.m_nodes[0].m_x).normalized();
        const btVector3 w=u.cross(body.m_nodes[2].m_x-body.m_nodes[0].m_x).normalized();
        const btVector3 v=w.cross(u);
        return btMatrix3x3(u.x(),v.x(),w.x(),u.y(),v.y(),w.y(),u.z(),v.z(),w.z());
    };
    const btMatrix3x3 frameB=frame(b);
    std::vector<btVector3> initial;for(const auto& link:world.getDeformableSoftLinks()) initial.push_back(a.m_nodes[link.nodeA].m_x-b.m_nodes[link.nodeB].m_x);
    for(int step=0;step<250;++step) require(world.stepSimulation(.002,0)==1&&!world.hasDeformableStepFailed(),"spinning soft-linked step accepted");
    const btMatrix3x3 rotation=frame(b)*frameB.transpose();
    const btScalar angle=btAcos(btMin(btScalar(1),(rotation[0][0]+rotation[1][1]+rotation[2][2]-1)/2));
    require(angle>btScalar(.5),"soft-linked pair rotates freely");
    btScalar offsetError=0,strain=0;
    for(size_t i=0;i<initial.size();++i)
    {
        const auto& link=world.getDeformableSoftLinks()[i];
        offsetError=btMax(offsetError,(a.m_nodes[link.nodeA].m_x-b.m_nodes[link.nodeB].m_x-rotation*initial[i]).length()/unit);
    }
    const int edges[][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
    for(const auto& e:edges)
    {
        strain=btMax(strain,btFabs((a.m_nodes[e[1]].m_x-a.m_nodes[e[0]].m_x).length()/(positionsA[e[1]]-positionsA[e[0]]).length()-1));
        strain=btMax(strain,btFabs((b.m_nodes[e[1]].m_x-b.m_nodes[e[0]].m_x).length()/(positionsB[e[1]]-positionsB[e[0]]).length()-1));
    }
    std::printf("soft link offset error after %.3f rad (mm): %g, largest edge strain %g\n",double(angle),double(offsetError),double(strain));
    // A world-fixed offset would be off by about 1 mm and would distort both bodies.
    require(offsetError<.02&&strain<.01,"soft link offsets rotate with the bodies without distorting them");

    require(world.removeDeformableSoftLinksByUserIndex(8)==0&&world.removeDeformableSoftLinksByUserIndex(7)==4,"soft links removed by user index");
    require(world.stepSimulation(.001,0)==1&&!world.hasDeformableStepFailed(),"soft link removal while GPU state is cached");
    require(world.appendDeformableSoftLinks(&b,&a,{{3,0}},9)==1,"reverse soft link created");
    world.removeForce(&b,&materialB);world.removeSoftBody(&b);
    require(world.getDeformableSoftLinks().empty(),"removing a soft body drops its links");
    require(world.stepSimulation(.001,0)==1&&!world.hasDeformableStepFailed(),"remaining body steps after linked body removal");
    world.removeForce(&a,&materialA);world.removeSoftBody(&a);
}

static void testKinematicJoint(btScalar metersPerUnit)
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;btCollisionDispatcher dispatcher(&configuration);btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,metersPerUnit,2,20,0);world.setGravity(btVector3(0,0,0));
    const btScalar unit=btScalar(.001)/metersPerUnit;
    btBoxShape shape(btVector3(unit,unit,unit));btVector3 inertia;shape.calculateLocalInertia(2,inertia);
    btRigidBody body(2,nullptr,&shape,inertia),kinematic(0,nullptr,&shape);
    kinematic.setCollisionFlags(btCollisionObject::CF_KINEMATIC_OBJECT);kinematic.setActivationState(DISABLE_DEACTIVATION);
    world.addRigidBody(&body);world.addRigidBody(&kinematic);
    btTransform frame;frame.setIdentity();btGeneric6DofSpring2Constraint joint(kinematic,body,frame,frame);
    for(int i=0;i<6;++i){joint.setLimit(i,0,0);joint.setParam(BT_CONSTRAINT_STOP_ERP,1,i);}
    world.addConstraint(&joint,true);
    const btTransform target(btQuaternion(btVector3(0,0,1),.01),btVector3(.01*unit,0,0));kinematic.setWorldTransform(target);
    require(world.stepSimulation(.01,2,.005)==2&&!world.hasDeformableStepFailed(),"kinematic joint advances multiple world substeps");
    if(world.hasDeformableStepFailed()) std::fprintf(stderr,"kinematic: %s\n",world.getGpuXpbdTgsError().c_str());
    require((body.getWorldTransform().getOrigin()-target.getOrigin()).length()/unit<1.e-6,"joint follows interpolated kinematic translation");
    require(body.getWorldTransform().getRotation().angleShortestPath(target.getRotation())<1.e-5,"joint follows kinematic rotation");
    require((joint.getCalculatedTransformB().getOrigin()-body.getWorldTransform().getOrigin()).length()/unit<1.e-8,"joint frame getters are refreshed after GPU solve");
    require(kinematic.getWorldTransform()==target,"kinematic target is not changed by reaction forces");
    // FP32 joint corrections leave nanometre-per-second velocity residue; also bound drift over one second.
    for(int step=0;step<100;++step)
    {
        world.stepSimulation(.01,0);
        require(!world.hasDeformableStepFailed()&&body.getLinearVelocity().length()*metersPerUnit<1.e-8,
            "stopped kinematic target stops joint motion within FP32 precision");
        require((body.getWorldTransform().getOrigin()-target.getOrigin()).length()*metersPerUnit<1.e-9,
            "stopped kinematic joint does not accumulate position drift");
    }
    world.removeConstraint(&joint);world.removeRigidBody(&kinematic);
    for(int order=0;order<6;++order)
    {
        body.setWorldTransform(btTransform(btQuaternion(.1,.2,.3),btVector3(0,0,0)));body.setLinearVelocity(btVector3(0,0,0));body.setAngularVelocity(btVector3(0,0,0));
        btGeneric6DofSpring2Constraint fixed(btTypedConstraint::getFixedBody(),body,frame,frame,static_cast<RotateOrder>(order));
        for(int i=0;i<6;++i){fixed.setLimit(i,0,0);fixed.setParam(BT_CONSTRAINT_STOP_ERP,.5,i);}
        world.addConstraint(&fixed);world.stepSimulation(.01,0);
        require(!world.hasDeformableStepFailed(),"all joint rotation orders supported");
        require(body.getWorldTransform().getRotation().angleShortestPath(btQuaternion::getIdentity())<.001,"joint angular projection converges for every rotation order");
        world.removeConstraint(&fixed);
    }
    world.removeRigidBody(&body);
}

struct CallbackProbe : btActionInterface
{
    static int cpuDispatches;
    static bool nearCallback(btBroadphasePair& pair,btCollisionDispatcher& dispatcher,const btDispatcherInfo& info)
    {
        ++cpuDispatches;
        return btCollisionDispatcher::defaultNearCallback(pair,dispatcher,info);
    }
    btRigidBody* body=nullptr;std::vector<int> order;int solverCalls=0;bool contacts=false;btScalar solverTime=0;
    bool actionContacts=false;
    void updateAction(btCollisionWorld* w,btScalar) override
    {
        order.push_back(5);actionContacts=false;
        for(int i=0;i<w->getDispatcher()->getNumManifolds();++i)
            actionContacts|=w->getDispatcher()->getManifoldByIndexInternal(i)->getNumContacts()>0;
    }
    void debugDraw(btIDebugDraw*) override {}
    static CallbackProbe& get(btDynamicsWorld* w) {return *static_cast<CallbackProbe*>(w->getWorldUserInfo());}
    static void pre(btDynamicsWorld* w,btScalar) {auto& p=get(w);p.order.push_back(1);p.body->applyCentralForce(btVector3(2,0,0));}
    static void collision(btDynamicsWorld* w,btScalar)
    {
        auto& p=get(w);p.order.push_back(2);p.contacts=false;
        for(int i=0;i<w->getDispatcher()->getNumManifolds();++i)
            p.contacts|=w->getDispatcher()->getManifoldByIndexInternal(i)->getNumContacts()>0;
    }
    static void solver(btScalar time,btDeformableMultiBodyDynamicsWorld* w)
    {
        auto& p=get(w);p.order.push_back(++p.solverCalls%2?3:4);p.solverTime=time;
        if(p.solverCalls%2)p.body->applyCentralForce(btVector3(3,0,0));
    }
    static void post(btDynamicsWorld* w,btScalar) {get(w).order.push_back(6);}
};
int CallbackProbe::cpuDispatches=0;
static void testCallbacks()
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;btCollisionDispatcher dispatcher(&configuration);btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    CallbackProbe::cpuDispatches=0;dispatcher.setNearCallback(CallbackProbe::nearCallback);
    world.setGpuXpbdTgsSolver(true,1,2,20,0);world.setGravity(btVector3(0,0,0));
    btBoxShape shape(btVector3(1,1,1));btVector3 inertia;shape.calculateLocalInertia(1,inertia);
    btRigidBody body(1,nullptr,&shape,inertia),sensor(0,nullptr,&shape);
    sensor.setCollisionFlags(sensor.getCollisionFlags()|btCollisionObject::CF_NO_CONTACT_RESPONSE);
    world.addRigidBody(&body);world.addRigidBody(&sensor);
    CallbackProbe probe;probe.body=&body;
    world.setInternalTickCallback(CallbackProbe::pre,&probe,true);
    world.setInternalTickCallback(CallbackProbe::collision,&probe,false,true);
    world.setInternalTickCallback(CallbackProbe::post,&probe,false);
    world.setSolverCallback(CallbackProbe::solver);world.addAction(&probe);
    require(world.stepSimulation(.01,0)==1&&!world.hasDeformableStepFailed(),"GPU callback step");
    require(probe.order==std::vector<int>({1,2,3,4,5,6}),"GPU callbacks and actions preserve Bullet order");
    require(probe.contacts,"notification-only contacts are available to callbacks");
    require(btFabs(body.getLinearVelocity().x()-.05)<1.e-8,"callback forces reach the same GPU step without sensor response");
    require(btFabs(probe.solverTime-.01)<1.e-8,"solver callback receives completed physical time");
    const auto queryPose=body.getWorldTransform();const auto queryVelocity=body.getLinearVelocity();const auto queryOrder=probe.order;
    world.performDiscreteCollisionDetection();
    require(dispatcher.getNumManifolds()>0&&body.getWorldTransform()==queryPose&&body.getLinearVelocity()==queryVelocity&&probe.order==queryOrder,
        "explicit GPU collision query retains reports without advancing physics or firing tick callbacks");
    require(CallbackProbe::cpuDispatches==0,"GPU steps and explicit queries do not run CPU narrowphase");
    const int oldMask=sensor.getBroadphaseHandle()->m_collisionFilterMask;
    sensor.getBroadphaseHandle()->m_collisionFilterMask=0;
    world.performDiscreteCollisionDetection();
    require(dispatcher.getNumManifolds()==0,"mask changes suppress GPU notification pairs immediately");
    sensor.getBroadphaseHandle()->m_collisionFilterMask=oldMask;
    world.performDiscreteCollisionDetection();
    require(dispatcher.getNumManifolds()>0,"mask restoration restores GPU notification pairs");
    body.setIgnoreCollisionCheck(&sensor,true);
    world.performDiscreteCollisionDetection();
    require(dispatcher.getNumManifolds()==0,"custom exclusions still suppress mask-compatible notifications");
    body.setIgnoreCollisionCheck(&sensor,false);
    world.performDiscreteCollisionDetection();
    require(dispatcher.getNumManifolds()>0,"removing custom exclusions restores notifications");

    sensor.setCollisionFlags(sensor.getCollisionFlags()|btCollisionObject::CF_FIND_ONLY_FIRST_TOUCH);
    world.performDiscreteCollisionDetection();
    require(CallbackProbe::cpuDispatches>0&&body.getWorldTransform()==queryPose&&probe.order==queryOrder,
        "explicit touch inspection preserves CPU margin semantics without advancing physics");
    sensor.setCollisionFlags(sensor.getCollisionFlags()&~btCollisionObject::CF_FIND_ONLY_FIRST_TOUCH);
    CallbackProbe::cpuDispatches=0;
    sensor.setWorldTransform(btTransform(btQuaternion::getIdentity(),btVector3(10,0,0)));probe.order.clear();
    require(world.stepSimulation(.01,0)==1&&!world.hasDeformableStepFailed(),"second GPU callback step");
    require(!probe.contacts,"separated notification contacts disappear on next callback");
    require(CallbackProbe::cpuDispatches==0,"GPU stepping after inspection does not retain a CPU collision pass");
    require(probe.order==std::vector<int>({1,2,3,4,5,6}),"callbacks fire once per outer step on cached GPU state");
    const auto beforeCountRequest=body.getWorldTransform();
    for(int mode=0;mode<2;++mode)
    {
        world.setGpuXpbdTgsSolver(true,1,2,20,0,mode);
        sensor.setCollisionFlags(sensor.getCollisionFlags()|btCollisionObject::CF_ONLY_GATHER_CONTACT_COUNTS);probe.order.clear();
        require(world.stepSimulation(.01,0)==0&&world.hasDeformableStepFailed(),"GPU qualities reject contact-count collection");
        require(world.getGpuXpbdTgsError().find("Contact-count collection")!=std::string::npos,"count rejection explains unsupported operation");
        require(body.getWorldTransform()==beforeCountRequest&&probe.order==std::vector<int>({1}),"count rejection precedes collision traversal and preserves poses");
    }
    sensor.setCollisionFlags(sensor.getCollisionFlags()&~btCollisionObject::CF_ONLY_GATHER_CONTACT_COUNTS);
    require(world.stepSimulation(.01,0)==1&&!world.hasDeformableStepFailed(),"clearing count mode allows GPU simulation to resume");
    world.setInternalTickCallback(nullptr,&probe,true);
    world.setInternalTickCallback(nullptr,&probe,false,true);
    world.setInternalTickCallback(nullptr,&probe,false);
    world.setSolverCallback(nullptr);
    world.removeRigidBody(&sensor);sensor.setWorldTransform(body.getWorldTransform());world.addRigidBody(&sensor);
    probe.order.clear();
    require(world.stepSimulation(.01,0)==1&&!world.hasDeformableStepFailed(),"action-only GPU step");
    require(probe.order==std::vector<int>({5})&&probe.actionContacts,"actions receive GPU contacts without tick callbacks");
    world.removeAction(&probe);world.removeRigidBody(&sensor);world.addRigidBody(&sensor);
    world.setInternalTickCallback(CallbackProbe::pre,&probe,true);probe.order.clear();
    require(world.stepSimulation(.01,0)==1&&!world.hasDeformableStepFailed(),"pre-tick-only GPU step");
    require(probe.order==std::vector<int>({1})&&dispatcher.getNumManifolds()>0,"pre-tick-only worlds retain contacts for their next callback");
    world.removeRigidBody(&sensor);world.removeRigidBody(&body);
    require(dispatcher.getNumManifolds()==0,"removing bodies releases GPU callback manifolds");
}

static void testToleratedContact(bool gpu, bool touching)
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;btCollisionDispatcher dispatcher(&configuration);btDbvtBroadphase broadphase;
    btGImpactCollisionAlgorithm::registerAlgorithm(&dispatcher);
    btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(gpu,1,1,1,0);world.setGravity(btVector3(0,0,0));
    btTriangleMesh ma,mb;
    ma.addTriangle(btVector3(-1,-1,0),btVector3(1,-1,0),btVector3(0,1,0));
    mb.addTriangle(btVector3(.25,-.5,-1),btVector3(.25,-.5,1),btVector3(.25,.5,0));
    btGImpactMeshShape sa(&ma),sb(&mb);sa.updateBound();sb.updateBound();
    btRigidBody a(1,nullptr,&sa,btVector3(1,1,1)),b(0,nullptr,&sb);
    a.setToleratedCollisionAll(btCollisionObject::InitialCollisionTolerance::HIGH_DETAIL);
    if(touching) a.setCollisionFlags(a.getCollisionFlags()|btCollisionObject::CF_FIND_ONLY_FIRST_TOUCH);
    world.addRigidBody(&a);world.addRigidBody(&b);
    dispatcher.reportToleratedContacts=true;
    auto tick=[&](){if(gpu) world.stepSimulation(.001,0);else world.performDiscreteCollisionDetection();};
    tick();
    require(!world.hasDeformableStepFailed(),"tolerated contact query succeeds");
    require(dispatcher.toleratedContacts.size()==1,"one tolerated witness per body pair in either solver");
    for(const auto& entry:dispatcher.toleratedContacts)
    {
        const auto& hit=entry.second;
        require(hit.triangleA==0&&hit.triangleB==0&&btFabs(hit.normal.length()-1)<1.e-6,"tolerated witness triangle IDs and unit surface normal");
        require(std::isfinite(double(hit.point.x())),"finite tolerated witness position");
        require(btFabs(hit.point.x()-.25)<1.e-6&&btFabs(hit.point.z())<1.e-6&&hit.point.y()>=-.500001&&hit.point.y()<=.500001,
            "tolerated marker lies on both triangles' intersection segment, not at a centroid");
    }
    for(int i=0;i<dispatcher.getNumManifolds();++i)
        require(dispatcher.getManifoldByIndexInternal(i)->getNumContacts()==0,"tolerated witnesses never enter response manifolds");
    require(a.getLinearVelocity().length2()==0,"tolerated query does not apply impulses");
    auto t=a.getWorldTransform();t.setOrigin(btVector3(10,0,0));a.setWorldTransform(t);world.updateSingleAabb(&a);tick();
    require(dispatcher.toleratedContacts.empty(),"separation clears tolerated witnesses");
    t.setOrigin(btVector3(0,0,0));a.setWorldTransform(t);world.updateSingleAabb(&a);dispatcher.reportToleratedContacts=false;
    world.setInternalTickCallback([](btDynamicsWorld*,btScalar){});tick();
    require(dispatcher.toleratedContacts.empty()&&!dispatcher.getInitialCollisionParticipants().empty(),"disabled visualization retains tolerance without witness storage");
    dispatcher.reportToleratedContacts=true;tick();
    require(dispatcher.toleratedContacts.size()==1,"re-enabling visualization restores witness");
    world.removeRigidBody(&a);
    require(dispatcher.toleratedContacts.empty(),"removing a body clears its witness pointers");
    world.removeRigidBody(&b);
}

static void testMovingToleratedIntersection()
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;btCollisionDispatcher dispatcher(&configuration);btDbvtBroadphase broadphase;
    btGImpactCollisionAlgorithm::registerAlgorithm(&dispatcher);
    btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,.001,1,1,0);world.setGravity(btVector3(0,0,0));
    btTriangleMesh boxMesh,planeMesh;
    const btVector3 vertices[]={btVector3(-50,-50,-50),btVector3(50,-50,-50),btVector3(50,50,-50),btVector3(-50,50,-50),
        btVector3(-50,-50,50),btVector3(50,-50,50),btVector3(50,50,50),btVector3(-50,50,50)};
    const int faces[][3]={{0,2,1},{0,3,2},{4,5,6},{4,6,7},{0,1,5},{0,5,4},{1,2,6},{1,6,5},{2,3,7},{2,7,6},{3,0,4},{3,4,7}};
    for(const auto& f:faces) boxMesh.addTriangle(vertices[f[0]],vertices[f[1]],vertices[f[2]]);
    planeMesh.addTriangle(btVector3(-500,-500,0),btVector3(500,-500,0),btVector3(500,500,0));
    planeMesh.addTriangle(btVector3(-500,-500,0),btVector3(500,500,0),btVector3(-500,500,0));
    btGImpactMeshShape boxShape(&boxMesh),planeShape(&planeMesh);boxShape.updateBound();planeShape.updateBound();
    btRigidBody box(1,nullptr,&boxShape,btVector3(1000,1000,1000)),plane(0,nullptr,&planeShape);
    box.setToleratedCollisionAll(btCollisionObject::InitialCollisionTolerance::HIGH_DETAIL);
    world.addRigidBody(&box);world.addRigidBody(&plane);dispatcher.reportToleratedContacts=true;
    for(btScalar x : {btScalar(0),btScalar(.003731),btScalar(.12739),btScalar(1.34567),btScalar(5.6789)})
    {
        auto pose=btTransform(btQuaternion::getIdentity(),btVector3(x,0,0));box.setWorldTransform(pose);world.updateSingleAabb(&box);
        world.performDiscreteCollisionDetection();
        require(!world.hasDeformableStepFailed(),"moving tolerated intersection query succeeds");
        if(dispatcher.getInitialCollisionParticipants().empty()) std::fprintf(stderr,"missing tolerance at x=%g\n",double(x));
        require(!dispatcher.getInitialCollisionParticipants().empty(),"embedded cube retains tolerance after tangential movement");
        require(dispatcher.toleratedContacts.size()==1,"embedded cube has a tolerated intersection witness");
    }
    box.setWorldTransform(btTransform(btQuaternion::getIdentity(),btVector3(0,0,50.01)));world.updateSingleAabb(&box);
    world.performDiscreteCollisionDetection();
    require(dispatcher.getInitialCollisionParticipants().empty(),"separated cube does not retain initial tolerance");
    world.removeRigidBody(&box);world.removeRigidBody(&plane);
}


struct CacheTestBody:btRigidBody
{
    mutable int checks=0;
    bool allow=true,cacheable=true;
    explicit CacheTestBody(btCollisionShape* shape):btRigidBody(1,nullptr,shape,btVector3(1,1,1)) {setCheckCollideWith(true);}
    bool checkCollideWithOverride(const btCollisionObject* other) const override
    {++checks;return allow&&btRigidBody::checkCollideWithOverride(other);}
    bool appendCollisionFilterCacheKey(std::vector<std::uint64_t>& key) const override
    {
        btCollisionObject::appendCollisionFilterCacheKey(key);
        if(cacheable) key.push_back(allow);
        return cacheable;
    }
};
static void testCollisionFilterCache()
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;btCollisionDispatcher dispatcher(&configuration);btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,1,1,1,0);world.setGravity(btVector3(0,0,0));
    btBoxShape shape(btVector3(1,1,1));CacheTestBody body(&shape);btRigidBody sensor(0,nullptr,&shape),replacement(0,nullptr,&shape);
    sensor.setWorldTransform(btTransform(btQuaternion::getIdentity(),btVector3(1,0,0)));
    sensor.setCollisionFlags(sensor.getCollisionFlags()|btCollisionObject::CF_NO_CONTACT_RESPONSE);
    replacement.setWorldTransform(sensor.getWorldTransform());replacement.setCollisionFlags(sensor.getCollisionFlags());
    world.addRigidBody(&body);world.addRigidBody(&sensor);
    const auto query=[&]() {
        world.performDiscreteCollisionDetection();require(!world.hasDeformableStepFailed(),"filter-cache query succeeds");
        int contacts=0;for(int i=0;i<dispatcher.getNumManifolds();++i) contacts+=dispatcher.getManifoldByIndexInternal(i)->getNumContacts();
        return contacts>0;
    };
    require(query(),"cache fixture reports contact");const int firstChecks=body.checks;
    require(query()&&body.checks==firstChecks,"unchanged custom filters are not reevaluated");
    body.allow=false;require(!query(),"custom membership change invalidates cache");
    body.allow=true;require(query(),"custom membership restoration invalidates cache");
    body.setIgnoreCollisionCheck(&sensor,true);require(!query(),"ignore addition invalidates cache");
    body.setIgnoreCollisionCheck(&sensor,false);require(query(),"ignore removal invalidates cache");
    sensor.setIgnoreCollisionCheck(&body,true);require(!query(),"reverse ignore addition invalidates cache");
    sensor.setIgnoreCollisionCheck(&body,false);require(query(),"reverse ignore removal invalidates cache");
    const int mask=body.getBroadphaseHandle()->m_collisionFilterMask;
    body.getBroadphaseHandle()->m_collisionFilterMask=0;require(!query(),"mask change invalidates cache");
    body.getBroadphaseHandle()->m_collisionFilterMask=mask;require(query(),"mask restoration invalidates cache");
    body.allow=false;body.setCheckCollideWith(false);require(query(),"disabling custom dispatch invalidates cache");
    body.setCheckCollideWith(true);require(!query(),"enabling custom dispatch invalidates cache");body.allow=true;
    body.cacheable=false;require(query(),"unkeyed custom filter works");const int unkeyedChecks=body.checks;
    require(query()&&body.checks>unkeyedChecks,"unknown custom filters remain uncached");
    body.allow=false;require(!query(),"unknown custom filter mutations remain live");body.allow=true;body.cacheable=true;
    world.removeRigidBody(&sensor);world.addRigidBody(&replacement);require(query(),"replacement body invalidates cached IDs");
    world.removeRigidBody(&body);world.addRigidBody(&body);require(query(),"body reordering invalidates cached IDs");
    replacement.setCollisionFlags(replacement.getCollisionFlags()&~btCollisionObject::CF_NO_CONTACT_RESPONSE);
    body.setToleratedCollisionAll(btCollisionObject::InitialCollisionTolerance::HIGH_DETAIL);
    require(!query()&&!dispatcher.getInitialCollisionParticipants().empty(),"all-body tolerance replaces response with notification");
    body.setToleratedCollisionNone();require(query()&&dispatcher.getInitialCollisionParticipants().empty(),"ending tolerance restores response");
    body.setToleratedCollisionSome(btCollisionObject::InitialCollisionTolerance::HIGH_DETAIL,&replacement);
    require(!query()&&!dispatcher.getInitialCollisionParticipants().empty(),"pair-specific tolerance invalidates cache");
    // End tolerance in the collision callback; phase two must recompute filters in the same step.
    world.setWorldUserInfo(&body);
    world.setInternalTickCallback([](btDynamicsWorld* w,btScalar) {
        static_cast<CacheTestBody*>(w->getWorldUserInfo())->setToleratedCollisionNone();
    },&body,false,true);
    // Keep the response fixture inside the solver surface-contact envelope.
    replacement.setWorldTransform(btTransform(btQuaternion::getIdentity(),btVector3(1.999999,0,0)));
    const int beforeCallback=body.checks;
    require(world.stepSimulation(.002,0)==1&&!world.hasDeformableStepFailed(),"callback tolerance transition step succeeds");
    require(body.checks>beforeCallback&&body.getLinearVelocity().length2()>0,"callback tolerance change restores response in same step");
    body.setWorldTransform(btTransform::getIdentity());body.setLinearVelocity(btVector3(0,0,0));body.setAngularVelocity(btVector3(0,0,0));
    world.setInternalTickCallback([](btDynamicsWorld* w,btScalar) {
        auto& objects=w->getCollisionObjectArray();
        objects[0]->setIgnoreCollisionCheck(objects[1],true);
    },nullptr,false,true);
    require(world.stepSimulation(.002,0)==1&&!world.hasDeformableStepFailed(),"callback ignore transition step succeeds");
    require(body.getLinearVelocity().length2()==0,"callback ignore addition suppresses response in same step");
    world.setInternalTickCallback(nullptr,nullptr,false,true);
    world.removeRigidBody(&body);world.removeRigidBody(&replacement);
}

// A force that moves a node more than half the 0.1 mm contact margin per substep raises the substep count.
static void testAutomaticSubsteps()
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;
    btCollisionDispatcher dispatcher(&configuration);
    btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;
    btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,1,1,4);
    world.setGravity(btVector3(0,0,0));
    btVector3 positions[]={btVector3(0,0,0),btVector3(.01,0,0),btVector3(0,.01,0),btVector3(0,0,.01)};
    btScalar masses[]={1,1,1,1};
    btSoftBody body(&world.getWorldInfo(),4,positions,masses);
    body.appendTetra(0,1,2,3);
    body.initializeDmInverse();body.setFriction(0);body.m_cfg.collisions=0;
    world.addSoftBody(&body);
    btDeformableLinearElasticityForce material(1000,1000,0,0);
    world.addForce(&body,&material);
    // A static slab above the body, along the push: in reach when its face is 0.5 mm away, out of reach 90 mm away.
    btBoxShape slabShape(btVector3(.05,.005,.05));
    btRigidBody slab(0,nullptr,&slabShape);
    const auto placeSlab=[&](btScalar gap)
    {
        slab.setWorldTransform(btTransform(btQuaternion::getIdentity(),btVector3(0,btScalar(.015)+gap,0)));
        world.updateSingleAabb(&slab);
    };
    world.addRigidBody(&slab);
    placeSlab(btScalar(.09));
    btAlignedObjectArray<int> selected;for(int i=0;i<4;++i) selected.push_back(i);
    // 4 kN over four 1 kg nodes moves each 1 mm in a 1 ms step: ceil(sqrt(1/0.05))=5 substeps, snapped to 6.
    btDeformableNodalForce force(&body,selected,btVector3(4000,0,0));
    world.addForce(&force);
    const btScalar dt=.001;
    require(world.stepSimulation(dt,0)==1&&!world.hasDeformableStepFailed(),"forced step far from obstacles accepted");
    require(world.getGpuXpbdTgsSubstepsUsed()==1,"a force far from any obstacle needs no extra substeps");
    world.removeForce(&force);
    body.setVelocity(btVector3(0,0,0));
    world.stepSimulation(dt,0);
    btScalar top=-BT_LARGE_FLOAT;for(int i=0;i<body.m_nodes.size();++i) top=btMax(top,body.m_nodes[i].m_x.y());
    placeSlab(btScalar(.0005)+top-btScalar(.01));
    world.addForce(&force);
    require(world.stepSimulation(dt,0)==1&&!world.hasDeformableStepFailed(),"forced step near an obstacle accepted");
    require(world.getGpuXpbdTgsSubstepsUsed()==6&&!world.isGpuXpbdTgsSubstepLimitReached(),"force near an obstacle raises substeps to the next level");
    world.removeForce(&force);
    body.setVelocity(btVector3(0,0,0));
    for(int i=0;i<9;++i) world.stepSimulation(dt,0);
    require(world.getGpuXpbdTgsSubstepsUsed()==6,"substeps stay raised for 9 calm steps");
    world.stepSimulation(dt,0);
    require(world.getGpuXpbdTgsSubstepsUsed()==1,"after 10 calm steps substeps drop to what those steps needed");
    // 0.5 m/s moves 0.5 mm per 1 ms step: five 0.1 mm approaches, snapped to 6 substeps, but only with an obstacle in reach.
    placeSlab(btScalar(.09));
    body.setVelocity(btVector3(btScalar(.5),0,0));
    world.stepSimulation(dt,0);
    require(world.getGpuXpbdTgsSubstepsUsed()==1,"speed far from any obstacle needs no extra substeps");
    top=-BT_LARGE_FLOAT;for(int i=0;i<body.m_nodes.size();++i) top=btMax(top,body.m_nodes[i].m_x.y());
    placeSlab(btScalar(.0003)+top-btScalar(.01));
    // The approach one substep resolves does not grow with the contact search range: a 1 mm search still needs 6.
    world.setContactDiscoveryPadding(btScalar(.001));
    body.setVelocity(btVector3(btScalar(.5),0,0));
    world.stepSimulation(dt,0);
    require(world.getGpuXpbdTgsSubstepsUsed()==6,"a larger contact search does not lower substeps for speed");
    world.setContactDiscoveryPadding(-1);
    body.setVelocity(btVector3(0,0,0));
    for(int i=0;i<10;++i) world.stepSimulation(dt,0);
    require(world.getGpuXpbdTgsSubstepsUsed()==1,"substeps drop after 10 calm steps near an obstacle");
    body.setVelocity(btVector3(btScalar(.5),0,0));
    world.stepSimulation(dt,0);
    require(world.getGpuXpbdTgsSubstepsUsed()==6,"speed near an obstacle raises substeps to the next level");
    body.setVelocity(btVector3(0,0,0));
    world.setGpuXpbdTgsSolver(true,1,8,4);
    world.stepSimulation(dt,0);
    require(world.getGpuXpbdTgsSubstepsUsed()==8,"configured substeps remain the minimum");
    btDeformableNodalForce huge(&body,selected,btVector3(4.e7,0,0));
    world.addForce(&huge);
    require(world.stepSimulation(dt,0)==1&&!world.hasDeformableStepFailed(),"strongly forced step accepted");
    require(world.getGpuXpbdTgsSubstepsUsed()==64&&world.isGpuXpbdTgsSubstepLimitReached(),"substeps stop at 64 and report the limit");
    world.removeForce(&huge);
    world.removeRigidBody(&slab);
    world.removeSoftBody(&body);
}

// A force on one body raises substeps when a body attached to it is near an obstacle, though the forced body is not.
static void testAutomaticSubstepsThroughAttachments()
{
    btSoftBodyRigidBodyCollisionConfiguration configuration;btCollisionDispatcher dispatcher(&configuration);btDbvtBroadphase broadphase;
    btDeformableMultiBodyConstraintSolver constraints;btDeformableBodySolver solver;
    btDeformableMultiBodyDynamicsWorld world(&dispatcher,&broadphase,&constraints,&configuration,&solver);
    world.setGpuXpbdTgsSolver(true,1,1,4);world.setGravity(btVector3(0,0,0));
    btVector3 positionsA[]={btVector3(0,0,0),btVector3(.01,0,0),btVector3(0,.01,0),btVector3(0,0,.01)};
    btVector3 positionsB[4];for(int i=0;i<4;++i) positionsB[i]=positionsA[i]+btVector3(0,0,btScalar(.012));
    btScalar masses[]={1,1,1,1};
    btSoftBody a(&world.getWorldInfo(),4,positionsA,masses),b(&world.getWorldInfo(),4,positionsB,masses);
    for(auto* soft:{&a,&b}) {soft->appendTetra(0,1,2,3);soft->initializeDmInverse();soft->setFriction(0);soft->m_cfg.collisions=0;world.addSoftBody(soft);}
    a.setIgnoreCollisionCheck(&b,true);b.setIgnoreCollisionCheck(&a,true);
    btDeformableLinearElasticityForce materialA(1000,1000,0,0),materialB(1000,1000,0,0);
    world.addForce(&a,&materialA);world.addForce(&b,&materialB);
    // B's top face is 0.5 mm below the slab; A, which carries the force, is 12 mm further away.
    btBoxShape slabShape(btVector3(.05,.05,.005));
    btRigidBody slab(0,nullptr,&slabShape);
    slab.setWorldTransform(btTransform(btQuaternion::getIdentity(),btVector3(0,0,btScalar(.0275))));
    world.addRigidBody(&slab);
    btAlignedObjectArray<int> selected;for(int i=0;i<4;++i) selected.push_back(i);
    btDeformableNodalForce force(&a,selected,btVector3(4000,0,0));world.addForce(&force);
    const btScalar dt=.001;
    require(world.stepSimulation(dt,0)==1&&!world.hasDeformableStepFailed(),"unattached forced step accepted");
    require(world.getGpuXpbdTgsSubstepsUsed()==1,"a force on a body without obstacles in reach needs no extra substeps");
    require(world.appendDeformableSoftLinks(&a,&b,{{0,0},{1,1},{2,2},{3,3}},1)==4,"soft links created");    require(world.stepSimulation(dt,0)==1&&!world.hasDeformableStepFailed(),"attached forced step accepted");
    require(world.getGpuXpbdTgsSubstepsUsed()==6,"the attached body's obstacle raises substeps for the forced body");
    world.removeForce(&force);
    world.removeRigidBody(&slab);
    world.removeSoftBody(&b);world.removeSoftBody(&a);
}

int main()
{
    // TEMPORARY SWITCH: these checks cover the substep rule and impulse reporting without the motion limit and measured
    // substeps, which are on by default (the core tests cover the limit).
#ifdef _WIN32
    _putenv_s("BT_GPU_XPBD_MOTION_LIMIT","0");_putenv_s("BT_GPU_XPBD_PENETRATION_TOLERANCE","0");
#else
    setenv("BT_GPU_XPBD_MOTION_LIMIT","0",1);setenv("BT_GPU_XPBD_PENETRATION_TOLERANCE","0",1);
#endif
    testAutomaticSubsteps();
    testAutomaticSubstepsThroughAttachments();
    testCollisionFilterCache();
    testMovingToleratedIntersection();
    testToleratedContact(false,false);testToleratedContact(false,true);
    testToleratedContact(true,false);testToleratedContact(true,true);
    testCallbacks();
    testRigidWorld(1);testRigidWorld(.001);
    testSolverSwitchAnchorFreezes();
    testAnchoredWorld(1);testAnchoredWorld(.001);
    testSoftLinkedWorld(1);testSoftLinkedWorld(.001);
    testRigidAnchorGroup(1);testRigidAnchorGroup(.001);
    testKinematicJoint(1);testKinematicJoint(.001);

    testRefinedBoundary();
    testWorld(1);testWorld(.001);testWorld(1,true);testWorld(.001,true);
    testWorld(1,false,true);testWorld(.001,false,true);testWorld(.001,false,true,0);
    testWorld(1,true,false,50,true);testWorld(.001,true,false,50,true);
    const auto originDisplacement=firstForcedDisplacement(btVector3(0,0,0));
    const auto sceneDisplacement=firstForcedDisplacement(btVector3(400,-776,711));
    require((originDisplacement-sceneDisplacement).length()<1.e-6,"force response is invariant to the scene translation");
    testMousePicking(1,false);testMousePicking(.001,false);
    testMousePicking(1,true);testMousePicking(.001,true);
    std::printf("GPU XPBD world tests: %d failures\n",failures);
    return failures?1:0;
}
