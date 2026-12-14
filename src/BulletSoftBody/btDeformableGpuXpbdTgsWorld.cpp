// GPU XPBD TGS world adapter. All iterative mechanics and contact work stays in the backend.
#include "btDeformableMultiBodyDynamicsWorld.h"
#include "btDeformableBodySolver.h"
#include "btDeformableLinearElasticityForce.h"
#include "btDeformableNodalForce.h"
#include "btDeformableMousePickingForce.h"
#include "btDeformableDiagnostics.h"
#include "btGpuXpbdTgsBackend.h"
#include "BulletCollision/Gimpact/btGImpactShape.h"
#include "BulletCollision/CollisionShapes/btCompoundShape.h"
#include "BulletCollision/CollisionShapes/btConcaveShape.h"
#include "BulletCollision/CollisionShapes/btShapeHull.h"
#include "BulletDynamics/ConstraintSolver/btGeneric6DofSpring2Constraint.h"
#include <cstdlib>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <map>
#include <queue>
#include <cfloat>
#include "BulletCollision/BroadphaseCollision/btDbvt.h"
#include "LinearMath/btAabbUtil2.h"
#include "BulletCollision/NarrowPhaseCollision/btVoronoiSimplexSolver.h"

namespace
{
btGpuXpbdVec gpuVector(const btVector3& p, btScalar scale)
{
    return {double(p.x()*scale),double(p.y()*scale),double(p.z()*scale)};
}
btVector3 bulletVector(btGpuXpbdVec p, btScalar scale)
{
    return btVector3(p.x,p.y,p.z)/scale;
}
// Bullet damping d scales velocity by (1-d)^dt, so d=1 stops a body within every step regardless of dt.
// Cap the rate at a 1e-6 velocity reduction per step instead of an absolute rate, which short steps would barely feel.
double gpuDampingRate(btScalar damping, btScalar timeStep)
{
    if(!(damping>0)) return 0;
    const double perStep=-std::log(1.e-6)/double(timeStep);
    return damping>=1?perStep:std::min(perStep,-std::log(1-double(damping)));
}
// Soft drag scales velocity by (1 - drag) once per step, as btDeformableBodySolver::predictDeformableMotion does.
double gpuDragRate(btScalar drag, btScalar timeStep)
{
    if(!(drag>0)) return 0;
    const double perStep=-std::log(1.e-6)/double(timeStep);
    return drag>=1?perStep:std::min(perStep,-std::log(1-double(drag))/double(timeStep));
}
template<class T> void appendKey(std::vector<unsigned char>& key, const T& value)
{
    const auto* bytes=reinterpret_cast<const unsigned char*>(&value);
    key.insert(key.end(),bytes,bytes+sizeof(value));
}
void appendTransform(std::vector<unsigned char>& key,const btTransform& transform)
{
    for(int i=0;i<3;++i)
    {
        appendKey(key,transform.getOrigin()[i]);
        for(int j=0;j<3;++j) appendKey(key,transform.getBasis()[i][j]);
    }
}
bool identityBasis(const btMatrix3x3& basis)
{
    for(int i=0;i<3;++i) for(int j=0;j<3;++j)
        if(btFabs(basis[i][j]-btScalar(i==j))>btScalar(1.e-7)) return false;
    return true;
}
void shapeKey(std::vector<unsigned char>& key,const btCollisionShape* shape)
{
    appendKey(key,shape);
    for(int i=0;i<3;++i) appendKey(key,shape->getLocalScaling()[i]);
    if(shape->isCompound())
    {
        const auto* compound=static_cast<const btCompoundShape*>(shape);
        appendKey(key,compound->getNumChildShapes());
        for(int i=0;i<compound->getNumChildShapes();++i)
        {
            appendTransform(key,compound->getChildTransform(i));
            shapeKey(key,compound->getChildShape(i));
        }
    }
}
double vectorLength(const btGpuXpbdVec& v) { return std::sqrt(v.x*v.x+v.y*v.y+v.z*v.z); }
// Counts the automatic substep choice snaps to: the backend keeps one CUDA graph per count it runs.
constexpr int automaticSubstepLevels[]={1,2,3,4,6,8,12,16,24,32,48,64};
// Steps the required count must stay lower before the automatic count drops to it.
constexpr int automaticSubstepCalmSteps=10;
// Approach (mm) one substep resolves against many contacts; a solver property, independent of the contact search range.
constexpr double automaticSubstepApproach=.1;
}

struct btDeformableGpuXpbdTgsWorld
{
    btGpuXpbdTgsBackend backend;
    btDispatcher* dispatcher=nullptr;
    std::vector<btPersistentManifold*> manifolds;
    void clearContacts()
    {
        for(auto* manifold:manifolds) dispatcher->releaseManifold(manifold);
        manifolds.clear();
    }
    ~btDeformableGpuXpbdTgsWorld(){clearContacts();}
    std::vector<unsigned char> key;
    std::vector<btGpuXpbdNode> accepted;
    // Per-step inputs keep their capacity between steps.
    std::vector<btGpuXpbdNode> nodes;
    std::vector<btGpuXpbdVec> forces,nodeMotion;
    std::vector<btVector3> external;
    std::vector<double> inverseMasses;
    std::vector<unsigned char> nextKey;
    std::vector<btRigidBody*> nextRigidBodies;
    std::vector<btGpuXpbdRigid> nextRigidStates;
    std::vector<btGpuXpbdAttachment> nextAttachments;
    std::vector<btGpuXpbdDisabledPair> disabled;
    std::vector<btGpuXpbdNotificationPair> notifications;
    std::vector<std::uint64_t> filterKey;
    bool filterCacheValid=false;
    std::vector<btGpuXpbdAttachment> attachments;
    std::vector<btGpuXpbdJoint> joints;
    std::vector<int> selfBodies;
    std::vector<btGpuXpbdSurfaceVertex> vertices;
    std::vector<btGpuXpbdSurfaceTriangle> triangles;
    std::string error;
    bool hasTargets=false;
    btVector3 origin=btVector3(0,0,0);
    bool hasOrigin=false,originMoving=false;

    int automaticSubsteps=1,calmSteps=0,calmLevel=1;

    bool fail(const char* message) { error=message;return false; }
    bool checked(int result) { if(!result) error=backend.error();return result!=0; }

    // Near an obstacle, contacts are swept along velocity only, so force motion (over the whole step, divided by n^2
    // for n substeps) is held to half the contact margin to be found in time. Velocity motion is swept, but one substep
    // resolves only so much approach against many contacts, so speed motion (divided by n) is held to automaticSubstepApproach.
    // Returns the level for this step and the substep count the bounds require.
    std::pair<int,double> chooseSubsteps(double forceMotion,double speedMotion,double margin)
    {
        const double required=std::max(std::ceil(std::sqrt(forceMotion/(.5*margin))),std::ceil(speedMotion/automaticSubstepApproach));
        const int highest=automaticSubstepLevels[std::size(automaticSubstepLevels)-1];
        int level=highest;
        for(int candidate:automaticSubstepLevels) if(candidate>=required) {level=candidate;break;}
        if(level>=automaticSubsteps) {automaticSubsteps=level;calmSteps=0;}
        else
        {
            // Drop to the highest level the calm steps needed, so a fluctuating force does not keep switching graphs.
            calmLevel=calmSteps?std::max(calmLevel,level):level;
            if(++calmSteps>=automaticSubstepCalmSteps) {automaticSubsteps=calmLevel;calmSteps=0;}
        }
        return {automaticSubsteps,required};
    }

    // Measured substeps: the force bound as above, otherwise the level holds until penetration repeats a step (raise) or
    // the wait passes at it (try one level lower). A lower level counts as good once it holds for the whole wait; failing
    // before that doubles the wait, holding halves it. Counted in steps: a failed try costs one step, so the longest wait
    // bounds that cost to a few percent while keeping the drop quick.
    static constexpr int measuredWaitShortest=automaticSubstepCalmSteps,measuredWaitLongest=4*automaticSubstepCalmSteps;
    int measuredWait=measuredWaitShortest,measuredCalm=0,measuredProbation=0; // Probation: steps the level dropped to must still hold.
    std::pair<int,double> chooseMeasuredSubsteps(double forceMotion,double margin)
    {
        const double required=std::ceil(std::sqrt(forceMotion/(.5*margin)));
        int forced=automaticSubstepLevels[std::size(automaticSubstepLevels)-1];
        for(int candidate:automaticSubstepLevels) if(candidate>=required) {forced=candidate;break;}
        if(measuredProbation>0&&--measuredProbation==0) measuredWait=std::max(measuredWaitShortest,measuredWait/2);
        if(forced>=automaticSubsteps) { automaticSubsteps=forced;measuredCalm=measuredProbation=0; }
        else if(++measuredCalm>=measuredWait)
        {
            auto level=std::find(std::begin(automaticSubstepLevels),std::end(automaticSubstepLevels),automaticSubsteps);
            if(level!=std::begin(automaticSubstepLevels)) { automaticSubsteps=std::max(forced,*(level-1));measuredProbation=measuredWait; }
            measuredCalm=0;
        }
        return {automaticSubsteps,required};
    }
    int raiseMeasuredSubsteps()
    {
        if(measuredProbation>0) { measuredProbation=0;measuredWait=std::min(measuredWaitLongest,2*measuredWait); }
        auto level=std::upper_bound(std::begin(automaticSubstepLevels),std::end(automaticSubstepLevels),automaticSubsteps);
        if(level!=std::end(automaticSubstepLevels)) automaticSubsteps=*level;
        measuredCalm=0;
        return automaticSubsteps;
    }

    // Whether a body, its world bounds grown by how far it can move this step, can touch anything it collides
    // with outside its group. Disabled pairs (excluded, notification-only, tolerated) are not obstacles: no contact is resolved there.
    // bounds holds each object's world bounds; broadphase bounds would add Bullet's contact threshold (20 mm in a meter scene).
    bool obstacleInReach(const btCollisionObjectArray& objects,const std::vector<btGpuXpbdBodyFilter>& filters,
        const std::vector<std::pair<btVector3,btVector3>>& bounds,const std::vector<int>& group,int body,const btVector3& lower,const btVector3& upper) const
    {
        for(int i=0;i<objects.size();++i)
        {
            if(!objects[i]->getBroadphaseHandle()||!(filters[body].group&filters[i].mask)||!(filters[i].group&filters[body].mask)||
               std::find(group.begin(),group.end(),i)!=group.end()) continue;
            const btGpuXpbdDisabledPair pair{std::min(body,i),std::max(body,i)};
            if(std::binary_search(disabled.begin(),disabled.end(),pair,[](const auto& a,const auto& b){return std::tie(a.bodyA,a.bodyB)<std::tie(b.bodyA,b.bodyB);}))
                continue;
            if(TestAabbAgainstAabb2(lower,upper,bounds[i].first,bounds[i].second)) return true;
        }
        return false;
    }

    void staticTriangle(const btVector3* points,const btTransform& transform,btScalar scale,int body,int part=-1,int face=-1)
    {
        btGpuXpbdSurfaceTriangle triangle{};
        triangle.part=part;triangle.index=face;
        for(int i=0;i<3;++i)
        {
            triangle.vertices[i]=int(vertices.size());
            vertices.push_back({{-1,-1,-1,-1},{0,0,0,0},gpuVector(transform*points[i]-origin,scale),body});
        }
        triangles.push_back(triangle);
    }

    bool mesh(btGImpactMeshShape* shape,btSoftBody* soft,int offset,const btTransform& transform,btScalar scale,int body)
    {
        const auto* mapping=soft?soft->getCollisionShapeVertexToSimTetra():nullptr;
        if(soft&&!mapping) return fail("GPU XPBD mapped mesh has no tetrahedron embedding");
        if(soft&&!identityBasis(transform.getBasis())) return fail("GPU XPBD requires world-space simulation nodes and collision embedding");
        for(int part=0;part<shape->getMeshPartCount();++part)
        {
            auto* piece=shape->getMeshPart(part);
            if(soft&&(piece->getLocalScaling()-btVector3(1,1,1)).length2()>btScalar(1.e-14))
                return fail("GPU XPBD requires collision scaling baked into simulation nodes");
            piece->lockChildShapes();
            struct Unlock { btGImpactMeshShapePart* piece;~Unlock(){piece->unlockChildShapes();} } unlock{piece};
            const auto* manager=piece->getTrimeshPrimitiveManager();
            std::map<unsigned int,int> indices;
            for(int face=0;face<manager->get_primitive_count();++face)
            {
                unsigned int ids[3];manager->get_primitive_indices(face,ids[0],ids[1],ids[2]);
                btGpuXpbdSurfaceTriangle triangle{};
                triangle.part=part;triangle.index=face;
                for(int c=0;c<3;++c)
                {
                    auto found=indices.find(ids[c]);
                    if(found==indices.end())
                    {
                        btGpuXpbdSurfaceVertex vertex={{-1,-1,-1,-1},{0,0,0,0},{0,0,0},body};
                        if(soft)
                        {
                            if(ids[c]>=mapping->size()) return fail("GPU XPBD collision embedding index is invalid");
                            const auto& entry=(*mapping)[ids[c]];
                            if(entry.vertexToTetra>=unsigned(soft->m_tetras.size())) return fail("GPU XPBD collision tetrahedron is invalid");
                            const auto& tetra=soft->m_tetras[entry.vertexToTetra];
                            btScalar weightSum=0;
                            for(int j=0;j<4;++j)
                            {
                                vertex.nodes[j]=offset+int(tetra.m_n[j]-&soft->m_nodes[0]);
                                vertex.weights[j]=double(entry.baryCoordInTetra[j]);
                                weightSum+=btScalar(vertex.weights[j]);
                            }
                            vertex.offset=gpuVector(transform.getOrigin()+origin*(weightSum-1),scale);
                        }
                        else
                        {
                            btVector3 point;manager->get_vertex(ids[c],point,false);
                            vertex.offset=gpuVector(transform*point-origin,scale);
                        }
                        const int id=int(vertices.size());vertices.push_back(vertex);
                        found=indices.emplace(ids[c],id).first;
                    }
                    triangle.vertices[c]=found->second;
                }
                triangles.push_back(triangle);
            }
        }
        return true;
    }

    bool obstacle(btCollisionShape* shape,const btTransform& transform,btScalar scale,int body)
    {
        if(shape->isCompound())
        {
            auto* compound=static_cast<btCompoundShape*>(shape);
            for(int i=0;i<compound->getNumChildShapes();++i)
                if(!obstacle(compound->getChildShape(i),transform*compound->getChildTransform(i),scale,body)) return false;
            return true;
        }
        if(shape->getShapeType()==GIMPACT_SHAPE_PROXYTYPE)
        {
            auto* impact=static_cast<btGImpactShapeInterface*>(shape);
            if(impact->getGImpactShapeType()!=CONST_GIMPACT_TRIMESH_SHAPE) return fail("GPU XPBD requires triangle mesh obstacles");
            return mesh(static_cast<btGImpactMeshShape*>(shape),nullptr,0,transform,scale,body);
        }
        if(shape->isConvex())
        {
            btShapeHull hull(static_cast<btConvexShape*>(shape));
            if(!hull.buildHull(shape->getMargin())) return fail("Unable to build rigid convex collision surface");
            for(int i=0;i<hull.numTriangles();++i)
            {
                btVector3 p[3];for(int j=0;j<3;++j) p[j]=hull.getVertexPointer()[hull.getIndexPointer()[3*i+j]];
                staticTriangle(p,transform,scale,body);
            }
            return true;
        }
        if(!shape->isConcave()) return fail("GPU XPBD unsupported obstacle shape");
        struct Collector:btTriangleCallback
        {
            btDeformableGpuXpbdTgsWorld& output;const btTransform& transform;btScalar scale;int body;
            Collector(btDeformableGpuXpbdTgsWorld& o,const btTransform& t,btScalar s,int b):output(o),transform(t),scale(s),body(b){}
            void processTriangle(btVector3* p,int part,int face) override { output.staticTriangle(p,transform,scale,body,part,face); }
        } collector(*this,transform,scale,body);
        static_cast<btConcaveShape*>(shape)->processAllTriangles(&collector,btVector3(-BT_LARGE_FLOAT,-BT_LARGE_FLOAT,-BT_LARGE_FLOAT),btVector3(BT_LARGE_FLOAT,BT_LARGE_FLOAT,BT_LARGE_FLOAT));
        return true;
    }

    void boundarySamples(btSoftBody* soft,int offset,int body,const std::vector<btGpuXpbdNode>& rest,int firstTriangle)
    {
        if(firstTriangle>=int(triangles.size())) return;
        std::map<std::array<int,3>,int> faces;
        for(int t=0;t<soft->m_tetras.size();++t) for(int opposite=0;opposite<4;++opposite)
        {
            std::array<int,3> ids;int k=0;
            for(int j=0;j<4;++j) if(j!=opposite) ids[k++]=offset+int(soft->m_tetras[t].m_n[j]-&soft->m_nodes[0]);
            std::sort(ids.begin(),ids.end());++faces[ids];
        }
        std::vector<bool> boundaryNodes(soft->m_nodes.size(),false),represented(soft->m_nodes.size(),false);
        for(const auto& face:faces) if(face.second==1) for(int n:face.first) boundaryNodes[n-offset]=true;
        btVector3 low=bulletVector(rest[offset].position,1),high=low;
        for(int n=0;n<soft->m_nodes.size();++n) { auto p=bulletVector(rest[offset+n].position,1);low.setMin(p);high.setMax(p); }
        const btScalar tolerance=32*FLT_EPSILON*(high-low).length();
        std::vector<std::array<btVector3,3>> geometry(triangles.size()-firstTriangle);
        btDbvt tree;
        for(int i=firstTriangle;i<int(triangles.size());++i)
        {
            auto& points=geometry[i-firstTriangle];
            for(int c=0;c<3;++c)
            {
                const auto& v=vertices[triangles[i].vertices[c]];points[c]=bulletVector(v.offset,1);
                for(int j=0;j<4;++j) if(v.nodes[j]>=0) points[c]+=bulletVector(rest[v.nodes[j]].position,1)*v.weights[j];
                for(int j=0;j<4;++j) if(v.nodes[j]>=offset&&v.nodes[j]<offset+soft->m_nodes.size()&&
                    (points[c]-bulletVector(rest[v.nodes[j]].position,1)).length2()<=tolerance*tolerance&&v.weights[j]>1-8*FLT_EPSILON)
                    represented[v.nodes[j]-offset]=true;
            }
            btVector3 a=points[0],b=a;for(int j=1;j<3;++j) { a.setMin(points[j]);b.setMax(points[j]); }
            tree.insert(btDbvtVolume::FromMM(a,b),&points);
        }
        struct Query:btDbvt::ICollide
        {
            btVector3 point;btScalar tolerance2;bool found=false;btVoronoiSimplexSolver solver;
            Query(const btVector3& p,btScalar t):point(p),tolerance2(t*t){}
            void Process(const btDbvtNode* node)
            {
                if(found) return;
                const auto& t=*static_cast<const std::array<btVector3,3>*>(node->data);
                if((t[1]-t[0]).cross(t[2]-t[0]).length2()==0) return;
                btSubSimplexClosestResult result;
                solver.closestPtPointTriangle(point,t[0],t[1],t[2],result);
                found=(point-result.m_closestPointOnSimplex).length2()<=tolerance2;
            }
        };
        const btVector3 padding(tolerance,tolerance,tolerance);
        for(int n=0;n<soft->m_nodes.size();++n) if(boundaryNodes[n]&&!represented[n])
        {
            auto p=bulletVector(rest[offset+n].position,1);Query query(p,tolerance);
            tree.collideTV(tree.m_root,btDbvtVolume::FromMM(p-padding,p+padding),query);
            // Sample only coincident material nodes; the collision mesh still defines the shape.
            if(query.found) vertices.push_back({{offset+n,-1,-1,-1},{1,0,0,0},{0,0,0},body});
        }
    }
    void boundary(btSoftBody* soft,int offset,int body)
    {
        const int first=int(vertices.size());
        for(int n=0;n<soft->m_nodes.size();++n) vertices.push_back({{offset+n,-1,-1,-1},{1,0,0,0},{0,0,0},body});
        struct Face { std::array<int,3> oriented;int count=0; };
        std::map<std::array<int,3>,Face> faces;
        for(int t=0;t<soft->m_tetras.size();++t) for(int opposite=0;opposite<4;++opposite)
        {
            const auto& tetra=soft->m_tetras[t];std::array<int,3> ids,local;int k=0;
            for(int j=0;j<4;++j) if(j!=opposite) { local[k]=j;ids[k++]=int(tetra.m_n[j]-&soft->m_nodes[0]); }
            // Preserve rest winding when the solver is enabled in a deformed pose.
            const auto dm=tetra.m_Dm_inverse.inverse();
            const btVector3 rest[]={btVector3(0,0,0),dm.getColumn(0),dm.getColumn(1),dm.getColumn(2)};
            const auto& a=rest[local[0]];const auto& b=rest[local[1]];const auto& c=rest[local[2]];
            if((b-a).cross(c-a).dot(rest[opposite]-a)>0) std::swap(ids[1],ids[2]);
            auto key=ids;std::sort(key.begin(),key.end());auto& face=faces[key];face.oriented=ids;++face.count;
        }
        for(const auto& entry:faces) if(entry.second.count==1)
        {
            const auto& ids=entry.second.oriented;triangles.push_back({{first+ids[0],first+ids[1],first+ids[2]}});
        }
    }
};

bool btDeformableMultiBodyDynamicsWorld::setGpuXpbdTgsKinematicTargets(const std::vector<btGpuXpbdTgsWorldTarget>& targets)
{
    std::map<std::pair<int,int>,bool> used;
    for(const auto& target:targets)
    {
        const int index=m_softBodies.findLinearSearch(target.body);
        if(index>=m_softBodies.size()||target.node<0||target.node>=target.body->m_nodes.size()||target.body->isStaticObject()||
           !std::isfinite(double(target.position.x()))||!std::isfinite(double(target.position.y()))||!std::isfinite(double(target.position.z()))||
           !used.emplace(std::make_pair(index,target.node),true).second)
        {
            m_gpuXpbdTgsError="Invalid or duplicate GPU XPBD kinematic target";return false;
        }
    }
    m_gpuXpbdTgsTargets=targets;return true;
}

int btDeformableMultiBodyDynamicsWorld::appendDeformableSoftLinks(btSoftBody* bodyA,btSoftBody* bodyB,
    const std::vector<std::pair<int,int>>& nodePairs,int userIndex)
{
    if(!bodyA||!bodyB||bodyA==bodyB) {m_gpuXpbdTgsError="Soft links require two distinct soft bodies";return -1;}
    for(const auto& pair:nodePairs)
        if(pair.first<0||pair.first>=bodyA->m_nodes.size()||pair.second<0||pair.second>=bodyB->m_nodes.size())
            {m_gpuXpbdTgsError="Invalid soft link node index";return -1;}
    std::map<int,std::vector<int>> incident;
    for(const auto& pair:nodePairs) incident.try_emplace(pair.second);
    for(int t=0;t<bodyB->m_tetras.size();++t) for(int j=0;j<4;++j)
    {
        auto found=incident.find(int(bodyB->m_tetras[t].m_n[j]-&bodyB->m_nodes[0]));
        if(found!=incident.end()) found->second.push_back(t);
    }
    for(const auto& pair:nodePairs)
    {
        const int a=pair.first,b=pair.second;
        const btVector3 target=bodyA->m_nodes[a].m_x;
        btDeformableSoftLink link={bodyA,a,bodyB,b,-1,{1,0,0,0},target-bodyB->m_nodes[b].m_x,userIndex};
        btScalar bestInside=-SIMD_INFINITY;
        // The most enclosing incident tetrahedron keeps the embedding closest to interpolation.
        for(int t:incident[b])
        {
            const auto& tetra=bodyB->m_tetras[t];const btVector3 x0=tetra.m_n[0]->m_x;
            const btVector3 e1=tetra.m_n[1]->m_x-x0,e2=tetra.m_n[2]->m_x-x0,e3=tetra.m_n[3]->m_x-x0;
            const btMatrix3x3 edges(e1.x(),e2.x(),e3.x(),e1.y(),e2.y(),e3.y(),e1.z(),e2.z(),e3.z());
            const btScalar det=edges.determinant();
            if(!(btFabs(det)>btScalar(1.e-6)*e1.length()*e2.length()*e3.length())) continue;
            const btVector3 local=edges.inverse()*(target-x0);
            const btScalar weights[4]={1-local.x()-local.y()-local.z(),local.x(),local.y(),local.z()};
            const btScalar inside=btMin(btMin(weights[0],weights[1]),btMin(weights[2],weights[3]));
            // The GPU backend bounds weight magnitudes; farther points keep a world-space offset instead.
            const btScalar largest=btMax(btMax(btFabs(weights[0]),btFabs(weights[1])),btMax(btFabs(weights[2]),btFabs(weights[3])));
            if(inside<=bestInside||largest>32) continue;
            bestInside=inside;link.tetraB=t;
            btVector3 embedded(0,0,0);
            for(int j=0;j<4;++j) {link.weightsB[j]=weights[j];embedded+=tetra.m_n[j]->m_x*weights[j];}
            link.offset=target-embedded;
        }
        m_deformableSoftLinks.push_back(link);
    }
    return int(nodePairs.size());
}

int btDeformableMultiBodyDynamicsWorld::removeDeformableSoftLinksByUserIndex(int userIndex)
{
    auto& links=m_deformableSoftLinks;const auto size=links.size();
    links.erase(std::remove_if(links.begin(),links.end(),[&](const btDeformableSoftLink& link){return link.userIndex==userIndex;}),links.end());
    return int(size-links.size());
}

void btDeformableMultiBodyDynamicsWorld::clearGpuXpbdTgsKinematicTargets(btSoftBody* body)
{
    auto& targets=m_gpuXpbdTgsTargets;
    targets.erase(std::remove_if(targets.begin(),targets.end(),[&](const auto& target){return !body||target.body==body;}),targets.end());
}

bool btDeformableMultiBodyDynamicsWorld::setGpuXpbdTgsSettling(btSoftBody* body,btScalar speed,btScalar damping)
{
    if(!std::isfinite(double(speed))||!std::isfinite(double(damping))||speed<0||damping<0||
       (body&&(m_softBodies.findLinearSearch(body)>=m_softBodies.size()||body->isStaticObject()))||(!body&&(speed!=0||damping!=0)))
    {
        m_gpuXpbdTgsError="Invalid GPU XPBD settling body or parameters";return false;
    }
    m_gpuXpbdTgsSettlingBody=body;m_gpuXpbdTgsSettlingSpeed=speed;m_gpuXpbdTgsSettlingDamping=damping;return true;
}

void btDeformableMultiBodyDynamicsWorld::setGpuXpbdTgsSolver(bool enabled,btScalar metersPerUnit,int substeps,int iterations,btScalar maxMassRatio,int materialMode)
{
    if(m_gpuXpbdTgsEnabled!=enabled||m_gpuXpbdTgsMetersPerUnit!=metersPerUnit)
    {
        if(!m_gpuXpbdTgsEnabled&&enabled)
            for(int b=0;b<m_softBodies.size();++b)
                for(int a=0;a<m_softBodies[b]->m_deformableAnchors.size();++a)
                {
                    auto& anchor=m_softBodies[b]->m_deformableAnchors[a];
                    // GPU attachments replace CPU anchor freezes; retain independently fixed nodes.
                    anchor.m_node->m_frozen=btMax(0,anchor.m_node->m_frozen-anchor.m_freezeContribution);
                    anchor.m_freezeContribution=0;
                }
        if(m_gpuXpbdTgsEnabled&&!enabled)
            for(int b=0;b<m_softBodies.size();++b)
            {
                auto* body=m_softBodies[b];
                body->m_tetraScratches.resize(body->m_tetras.size());
                body->m_tetraScratchesTn.resize(body->m_tetras.size());
                body->advanceDeformation();
                body->updateLastSafeWorldTransform();
            }
        m_gpuXpbdTgsWorld.reset();m_gpuXpbdTgsError.clear();m_deformableStepFailed=false;
    }
    m_gpuXpbdTgsEnabled=enabled;m_gpuXpbdTgsMetersPerUnit=metersPerUnit;
    m_gpuXpbdTgsSubsteps=substeps;m_gpuXpbdTgsIterations=iterations;
    m_gpuXpbdTgsMaxMassRatio=maxMassRatio;
    m_gpuXpbdTgsMaterialMode=materialMode;
}

void btDeformableMultiBodyDynamicsWorld::setGpuXpbdTgsDevice(int device)
{
    if(m_gpuXpbdTgsDevice==device) return;
    m_gpuXpbdTgsDevice=device;m_gpuXpbdTgsDeviceUsed=-1;
    m_gpuXpbdTgsWorld.reset();m_gpuXpbdTgsError.clear();m_deformableStepFailed=false;
}

void btDeformableMultiBodyDynamicsWorld::clearGpuXpbdTgsContacts()
{
    if(m_gpuXpbdTgsWorld) m_gpuXpbdTgsWorld->clearContacts();
}
void btDeformableMultiBodyDynamicsWorld::removeRigidBody(btRigidBody* body)
{
    clearGpuXpbdTgsContacts();btMultiBodyDynamicsWorld::removeRigidBody(body);
}
void btDeformableMultiBodyDynamicsWorld::gpuXpbdTgsSingleStepSimulation(btScalar timeStep,bool queryOnly)
{
    m_gpuXpbdTgsContactImpulses.clear();m_gpuXpbdTgsImpulseError.clear();
    auto fail=[&](const std::string& reason)
    {
        m_deformableStepFailed=true;m_gpuXpbdTgsError=reason;
        btDeformableDiagnostics::write("STEP_FAILED","solver=gpu_xpbd_tgs reason=%s",reason.c_str());
    };
    const btScalar units=m_gpuXpbdTgsMetersPerUnit*1000;
    if(!std::isfinite(double(units))||units<=0||!std::isfinite(double(timeStep))||timeStep<=0)
        { fail("Invalid GPU XPBD units or time step");return; }
    if(!std::isfinite(double(m_gpuXpbdTgsMaxMassRatio))||m_gpuXpbdTgsMaxMassRatio<0||
       (m_gpuXpbdTgsMaxMassRatio>0&&m_gpuXpbdTgsMaxMassRatio<1))
        { fail("GPU XPBD mass ratio must be zero or at least one");return; }
    if(m_multiBodies.size())
        { fail("GPU XPBD articulated bodies are not implemented");return; }
    if(!queryOnly&&m_internalPreTickCallback) (*m_internalPreTickCallback)(this,timeStep);
    for(int i=0;i<m_collisionObjects.size();++i)
        if(m_collisionObjects[i]->getCollisionFlags()&btCollisionObject::CF_ONLY_GATHER_CONTACT_COUNTS)
        {
            fail("Contact-count collection is unsupported by GPU XPBD/TGS (Medium/High quality); use Low quality");
            return;
        }

    m_solverInfo.m_timeStep=timeStep;m_dispatchInfo.m_timeStep=timeStep;

    // CUDA context/kernel loading and scene upload precede graph capture on the first step.
    const bool initializing=!m_gpuXpbdTgsWorld;
    struct InitializationProgress
    {
        void* user;
        void (*callback)(void*,int);
        ~InitializationProgress() { if(callback) callback(user,100); }
    } progress{m_gpuXpbdTgsGraphProgressUser,initializing?m_gpuXpbdTgsGraphProgressCallback:nullptr};
    if(progress.callback) progress.callback(progress.user,50);
    if(!m_gpuXpbdTgsWorld) m_gpuXpbdTgsWorld=std::make_shared<btDeformableGpuXpbdTgsWorld>();
    auto& cache=*m_gpuXpbdTgsWorld;
    const bool backendReady=cache.backend.ready(m_gpuXpbdTgsDevice);
    m_gpuXpbdTgsDevices=cache.backend.devices();
    if(!backendReady) { fail(cache.backend.error());return; }
    const auto* api=cache.backend.api();void* state=cache.backend.state();
    m_gpuXpbdTgsDeviceUsed=api->device(state);
    api->setGraphProgressCallback(state,m_gpuXpbdTgsGraphProgressUser,initializing?nullptr:m_gpuXpbdTgsGraphProgressCallback);
    cache.dispatcher=getDispatcher();
    const bool callbacks=getDispatcher()->reportToleratedContacts||queryOnly||m_internalPreTickCallback||m_internalPostDiscreteCollisionDetectionTickCallback||m_internalTickCallback||m_solverCallback||m_actions.size();
    for(int phase=callbacks?0:1;phase<2;++phase)
    {
    std::vector<btSoftBody*> bodies;std::vector<int> offsets,owners;
    std::vector<const btDeformableLinearElasticityForce*> materials;
    auto& nodes=cache.nodes;auto& forces=cache.forces;nodes.clear();forces.clear();
    std::vector<btGpuXpbdSpring> springs;
    std::vector<int> selfBodies;
    auto& key=cache.nextKey;key.clear();appendKey(key,units);
    {
        size_t total=0;
        for(int b=0;b<m_softBodies.size();++b) total+=size_t(m_softBodies[b]->m_nodes.size());
        nodes.reserve(total);forces.reserve(total);
    }
    // Solver coordinates are floats relative to an origin subtracted in host precision. It is taken from a moving body,
    // where contacts are resolved: far from the origin a float step outgrows small gaps. A static origin is kept only
    // until something moves; moving it then rebuilds everything uploaded relative to the old one.
    if(!cache.originMoving)
    {
        const btVector3* anchor=nullptr;bool moving=false;
        for(int b=0;b<m_softBodies.size()&&!anchor;++b) if(m_softBodies[b]->m_nodes.size()) { anchor=&m_softBodies[b]->m_nodes[0].m_x;moving=true; }
        for(int i=0;i<m_collisionObjects.size()&&!anchor;++i)
            if(auto* rigid=btRigidBody::upcast(m_collisionObjects[i]);rigid&&!rigid->isStaticOrKinematicObject()) { anchor=&rigid->getWorldTransform().getOrigin();moving=true; }
        for(int i=0;i<m_collisionObjects.size()&&!anchor&&!cache.hasOrigin;++i)
            if(auto* rigid=btRigidBody::upcast(m_collisionObjects[i])) anchor=&rigid->getWorldTransform().getOrigin();
        if(anchor) { cache.origin=*anchor;cache.hasOrigin=true;cache.originMoving=moving;cache.key.clear(); }
    }
    for(int b=0;b<m_softBodies.size();++b)
    {
        auto* body=m_softBodies[b];
        if(!body->m_tetras.size()||body->m_anchors.size())
            { fail("GPU XPBD requires tetrahedral bodies; use deformable anchors instead of legacy soft anchors");return; }
        int owner=m_collisionObjects.findLinearSearch(body);
        if(owner>=m_collisionObjects.size()) { fail("GPU XPBD body is absent from the world");return; }
        if(body->hasContactResponse()&&(body->m_cfg.collisions&btSoftBody::fCollision::CL_SELF)) selfBodies.push_back(owner);
        const int offset=int(nodes.size());bodies.push_back(body);offsets.push_back(offset);owners.push_back(owner);
        btDeformableLinearElasticityForce* material=nullptr;
        auto& external=cache.external;external.assign(body->m_nodes.size(),btVector3(0,0,0));
        auto& objective=*m_deformableBodySolver->m_objective;
        for(int f=0;f<objective.m_lf.size();++f)
        {
            auto* force=objective.m_lf[f];bool attached=false;
            for(int j=0;j<force->m_softBodies.size();++j) attached|=force->m_softBodies[j]==body;
            if(!attached) continue;
            if(force->getForceType()==BT_LINEAR_ELASTICITY_FORCE)
            {
                if(material) { fail("Multiple GPU XPBD elastic materials on one body");return; }
                material=static_cast<btDeformableLinearElasticityForce*>(force);
            }
            else if(force->getForceType()==BT_NODAL_FORCE)
            {
                auto* nodal=static_cast<btDeformableNodalForce*>(force);int count=0;
                for(int j=0;j<nodal->nodeIndices().size();++j)
                {
                    int n=nodal->nodeIndices()[j];
                    if(n>=0&&n<body->m_nodes.size()&&body->m_nodes[n].m_im>0&&body->m_nodes[n].m_frozen<=0) ++count;
                }
                if(count&&body->isActive()) for(int j=0;j<nodal->nodeIndices().size();++j)
                {
                    int n=nodal->nodeIndices()[j];
                    if(n>=0&&n<body->m_nodes.size()&&body->m_nodes[n].m_im>0&&body->m_nodes[n].m_frozen<=0)
                        external[n]+=nodal->totalForce()/count;
                }
            }
            else if(force->getForceType()==BT_MOUSE_PICKING_FORCE)
            {
                std::vector<btDeformableMousePickingForce::NodeSpring> picked;
                static_cast<btDeformableMousePickingForce*>(force)->appendNodeSprings(picked);
                for(const auto& spring:picked)
                {
                    int n=0;while(n<body->m_nodes.size()&&spring.node!=&body->m_nodes[n]) ++n;
                    if(n==body->m_nodes.size()) continue;
                    springs.push_back({offset+n,gpuVector(spring.target-cache.origin,units),
                        double(spring.stiffness),double(spring.damping),double(spring.maxForce*units)});
                }
            }
            else if(force->getForceType()==BT_SHELL_FORCE) { fail("GPU XPBD does not support sheet metal shells; simulate them on the CPU");return; }
            else if(force->getForceType()!=BT_GRAVITY_FORCE) { fail("Unsupported GPU XPBD force type");return; }
        }
        if(!material||material->m_mu<=0||material->m_lambda<0) { fail("GPU XPBD requires a valid linear elastic material");return; }
        const btScalar mu=material->m_mu,lambda=material->m_lambda;
        btScalar minInverseMass=SIMD_INFINITY;
        for(int n=0;n<body->m_nodes.size();++n)
            if(body->m_nodes[n].m_im>0) minInverseMass=btMin(minInverseMass,body->m_nodes[n].m_im);
        // PhysX setMass raises the lightest nodal masses without renormalizing the total.
        const btScalar maxInverseMass=m_gpuXpbdTgsMaxMassRatio>0?minInverseMass*m_gpuXpbdTgsMaxMassRatio:SIMD_INFINITY;
        const double velocityDamping=gpuDragRate(body->m_cfg.drag,timeStep);
        for(int n=0;n<body->m_nodes.size();++n)
        {
            const auto& node=body->m_nodes[n];const btScalar inv=(node.m_frozen>0||body->isStaticObject())?0:btMin(node.m_im,maxInverseMass);
            nodes.push_back({gpuVector(node.m_x-cache.origin,units),double(inv),gpuVector(inv>0?node.m_v:btVector3(0,0,0),units),double(material->m_damping_alpha+velocityDamping)});
            const auto gravity=inv>0?getGravity()*(body->m_gravityFactor/inv):btVector3(0,0,0);
            forces.push_back(gpuVector(external[n]+node.m_f+gravity,units));
        }
        appendKey(key,body);appendKey(key,body->m_nodes.size());appendKey(key,body->getCollisionShapeVertexToSimTetra());
        // Tetrahedra are read only when the key changes: the revision covers their connectivity and rest shape.
        appendKey(key,body->m_tetras.size());appendKey(key,body->m_tetraRevision);
        appendKey(key,mu);appendKey(key,lambda);appendKey(key,material->m_damping_beta);
        materials.push_back(material);
    }
    auto& rigidBodies=cache.nextRigidBodies;auto& rigidStates=cache.nextRigidStates;
    rigidBodies.clear();rigidStates.clear();
    rigidBodies.reserve(m_collisionObjects.size());rigidStates.reserve(m_collisionObjects.size());
    std::map<const btRigidBody*,int> rigidIds;
    for(int i=0;i<m_collisionObjects.size();++i)
    {
        // Static rigids are uploaded as zero-velocity kinematic bodies, so a host move updates their
        // transform each step instead of re-uploading the whole collision scene.
        auto* rigid=btRigidBody::upcast(m_collisionObjects[i]);if(!rigid) continue;
        btGpuXpbdRigid r={};auto transform=rigid->getCenterOfMassTransform();
        const bool kinematic=rigid->isStaticOrKinematicObject();
        if(kinematic)
        {
            transform.getOrigin()-=rigid->getLinearVelocity()*m_gpuXpbdTgsKinematicTimeRemaining;
            const auto omega=rigid->getAngularVelocity();const auto speed=omega.length();
            if(speed>SIMD_EPSILON) transform.setRotation(btQuaternion(omega/speed,-speed*m_gpuXpbdTgsKinematicTimeRemaining)*transform.getRotation());
        }
        auto q=transform.getRotation();
        r.position=gpuVector(transform.getOrigin()-cache.origin,units);for(int j=0;j<4;++j) r.orientation[j]=q[j];
        r.linearVelocity=gpuVector(rigid->getLinearVelocity(),units);r.angularVelocity=gpuVector(rigid->getAngularVelocity(),1);
        if(!kinematic)
        {
            r.inverseMass=rigid->getInvMass();r.inverseInertia=gpuVector(rigid->getInvInertiaDiagLocal(),1/(units*units));
            r.force=gpuVector(rigid->getTotalForce()+rigid->getGravity()/rigid->getInvMass(),units);
            r.torque=gpuVector(rigid->getTotalTorque(),units*units);
        }
        else if(m_gpuXpbdTgsKinematicTimeRemaining<=0) r.linearVelocity=r.angularVelocity={0,0,0};
        r.linearDamping=gpuDampingRate(rigid->getLinearDamping(),timeStep);
        r.angularDamping=gpuDampingRate(rigid->getAngularDamping(),timeStep);
        rigidIds[rigid]=int(rigidBodies.size());rigidBodies.push_back(rigid);rigidStates.push_back(r);
        appendKey(key,rigid);appendKey(key,r.inverseMass);appendKey(key,r.inverseInertia);
    }
    std::vector<btGpuXpbdJoint> joints;
    for(int i=0;i<m_constraints.size();++i)
    {
        auto* constraint=m_constraints[i];if(!constraint->isEnabled()) continue;
        if(constraint->getConstraintType()!=D6_SPRING_2_CONSTRAINT_TYPE) {fail("GPU XPBD supports Generic6DofSpring2 rigid constraints");return;}
        auto* source=static_cast<btGeneric6DofSpring2Constraint*>(constraint);btGpuXpbdJoint joint={};
        joint.rotationOrder=source->getRotationOrder();
        const btRigidBody* ends[2]={&source->getRigidBodyA(),&source->getRigidBodyB()};
        btTransform frames[2]={source->getFrameOffsetA(),source->getFrameOffsetB()};
        for(int side=0;side<2;++side)
        {
            auto found=rigidIds.find(ends[side]);joint.bodies[side]=found==rigidIds.end()?-1:found->second;
            if(joint.bodies[side]<0)
            {
                if(!ends[side]->isStaticObject()) {fail("GPU XPBD constraint body is absent from world");return;}
                frames[side]=ends[side]->getWorldTransform()*frames[side];frames[side].getOrigin()-=cache.origin;
            }
            joint.points[side]=gpuVector(frames[side].getOrigin(),units);auto q=frames[side].getRotation();
            for(int k=0;k<4;++k) joint.orientations[side][k]=q[k];
        }
        auto* linear=source->getTranslationalLimitMotor();
        for(int axis=0;axis<6;++axis)
        {
            auto& a=joint.axes[axis];
            if(axis<3)
            {
                a={double(linear->m_lowerLimit[axis]*units),double(linear->m_upperLimit[axis]*units),double(linear->m_springStiffness[axis]),double(linear->m_springDamping[axis]),double(linear->m_equilibriumPoint[axis]*units),
                    double(linear->m_targetVelocity[axis]*units),double(linear->m_maxMotorForce[axis]*units),double(linear->m_servoTarget[axis]*units),double(linear->m_bounce[axis]),double(linear->m_stopERP[axis]),double(linear->m_stopCFM[axis]),double(linear->m_motorERP[axis]),double(linear->m_motorCFM[axis]),
                    (linear->m_enableSpring[axis]?1:0)|(linear->m_enableMotor[axis]?2:0)|(linear->m_servoMotor[axis]?4:0)|(linear->m_springStiffnessLimited[axis]?8:0)|(linear->m_springDampingLimited[axis]?16:0)};
            }
            else
            {
                auto* r=source->getRotationalLimitMotor(axis-3);
                a={double(r->m_loLimit),double(r->m_hiLimit),double(r->m_springStiffness*units*units),double(r->m_springDamping*units*units),double(r->m_equilibriumPoint),double(r->m_targetVelocity),double(r->m_maxMotorForce*units*units),double(r->m_servoTarget),double(r->m_bounce),double(r->m_stopERP),double(r->m_stopCFM/(units*units)),double(r->m_motorERP),double(r->m_motorCFM/(units*units)),
                    (r->m_enableSpring?1:0)|(r->m_enableMotor?2:0)|(r->m_servoMotor?4:0)|(r->m_springStiffnessLimited?8:0)|(r->m_springDampingLimited?16:0)};
            }
        }
        joints.push_back(joint);
    }
    if(nodes.empty()) {nodes.push_back({{0,0,0},0,{0,0,0},0});forces.push_back({0,0,0});}
    auto& attachments=cache.nextAttachments;attachments.clear();
    for(int b=0;b<int(bodies.size());++b) for(int a=0;a<bodies[b]->m_deformableAnchors.size();++a)
    {
        const auto& source=bodies[b]->m_deformableAnchors[a];
        if(!source.m_body) {fail("GPU XPBD anchor has no rigid body");return;}
        btGpuXpbdAttachment link={};link.a.rigid=link.b.rigid=-1;
        for(int j=0;j<4;++j) link.a.nodes[j]=link.b.nodes[j]=-1;
        link.a.nodes[0]=offsets[b]+int(source.m_node-&bodies[b]->m_nodes[0]);link.a.weights[0]=1;
        const auto found=rigidIds.find(source.m_body);
        if(found!=rigidIds.end()) {link.b.rigid=found->second;link.b.point=gpuVector(source.m_local,units);}
        else if(source.m_body->isStaticObject()) link.b.point=gpuVector(source.m_body->getWorldTransform()*source.m_local-cache.origin,units);
        else {fail("GPU XPBD anchor body is absent from the world");return;}
        attachments.push_back(link);
    }
    for(const auto& source:m_deformableSoftLinks)
    {
        const auto foundA=std::find(bodies.begin(),bodies.end(),source.bodyA),foundB=std::find(bodies.begin(),bodies.end(),source.bodyB);
        if(foundA==bodies.end()||foundB==bodies.end()) {fail("GPU XPBD soft link body is absent from the world");return;}
        if(source.nodeA>=source.bodyA->m_nodes.size()||source.nodeB>=source.bodyB->m_nodes.size()) {fail("GPU XPBD soft link node is invalid");return;}
        const int offsetA=offsets[foundA-bodies.begin()],offsetB=offsets[foundB-bodies.begin()];
        btGpuXpbdAttachment link={};link.a.rigid=link.b.rigid=-1;
        for(int j=0;j<4;++j) link.a.nodes[j]=link.b.nodes[j]=-1;
        link.a.nodes[0]=offsetA+source.nodeA;link.a.weights[0]=1;
        if(source.tetraB>=0)
        {
            if(source.tetraB>=source.bodyB->m_tetras.size()) {fail("GPU XPBD soft link tetrahedron is invalid");return;}
            const auto& tetra=source.bodyB->m_tetras[source.tetraB];
            for(int j=0;j<4;++j)
            {
                link.b.nodes[j]=offsetB+int(tetra.m_n[j]-&source.bodyB->m_nodes[0]);link.b.weights[j]=double(source.weightsB[j]);
            }
        }
        else {link.b.nodes[0]=offsetB+source.nodeB;link.b.weights[0]=1;}
        link.b.point=gpuVector(source.offset,units);
        attachments.push_back(link);
    }
    std::vector<btGpuXpbdTarget> targets;
    for(const auto& target:m_gpuXpbdTgsTargets)
    {
        auto found=std::find(bodies.begin(),bodies.end(),target.body);
        if(found==bodies.end()||target.node<0||target.node>=target.body->m_nodes.size())
            { fail("GPU XPBD kinematic target body or node is no longer available");return; }
        targets.push_back({offsets[found-bodies.begin()]+target.node,gpuVector(target.position-cache.origin,units)});
    }
    std::sort(targets.begin(),targets.end(),[](const auto& a,const auto& b){return a.node<b.node;});
    auto& inverseMasses=cache.inverseMasses;inverseMasses.resize(nodes.size());
    for(size_t n=0;n<nodes.size();++n) inverseMasses[n]=nodes[n].inverseMass;
    std::vector<double> friction;
    for(int i=0;i<m_collisionObjects.size();++i)
    {
        const auto* object=m_collisionObjects[i];appendKey(key,object);
        if(object->isStaticObject()&&!btRigidBody::upcast(object)) appendTransform(key,object->getWorldTransform());
        const btScalar coefficient=object->getFriction();
        if(!std::isfinite(double(coefficient))||coefficient<0) { fail("GPU XPBD friction must be finite and nonnegative");return; }
        friction.push_back(double(coefficient));appendKey(key,friction.back());
        shapeKey(key,object->getCollisionShape());
        if(!object->isStaticObject()&&!btRigidBody::upcast(object)&&std::find(bodies.begin(),bodies.end(),object)==bodies.end())
            { fail("GPU XPBD moving rigid obstacles are not implemented");return; }
    }
    const double margin=double(m_contactDiscoveryPadding>=0?btMax(btScalar(.0001),m_contactDiscoveryPadding*units):btScalar(.1));
    m_gpuXpbdTgsContactSearch=btScalar(margin)/units;
    appendKey(key,margin);
    if(cache.key!=key)
    {
        cache.filterCacheValid=false;cache.filterKey.clear();cache.notifications.clear();
        cache.key.clear();cache.accepted.clear();cache.disabled.clear();cache.attachments.clear();cache.joints.clear();cache.selfBodies.clear();cache.vertices.clear();cache.triangles.clear();
        // Reconstruct the undeformed geometry from element rest edges, even after a reset to a deformed pose.
        struct Edge { int node;btVector3 delta; };
        std::vector<std::vector<Edge>> edges(nodes.size());
        for(int b=0;b<int(bodies.size());++b) for(int t=0;t<bodies[b]->m_tetras.size();++t)
        {
            const auto& tetra=bodies[b]->m_tetras[t];auto rest=tetra.m_Dm_inverse.inverse();
            int a=offsets[b]+int(tetra.m_n[0]-&bodies[b]->m_nodes[0]);
            for(int j=1;j<4;++j)
            {
                int c=offsets[b]+int(tetra.m_n[j]-&bodies[b]->m_nodes[0]);auto delta=rest.getColumn(j-1)*units;
                edges[a].push_back({c,delta});edges[c].push_back({a,-delta});
            }
        }
        auto rest=nodes;std::vector<bool> visited(nodes.size(),false);std::queue<int> pending;
        for(int seed=0;seed<int(nodes.size());++seed) if(!visited[seed])
        {
            visited[seed]=true;pending.push(seed);
            while(!pending.empty())
            {
                int a=pending.front();pending.pop();
                for(const auto& edge:edges[a]) if(!visited[edge.node])
                {
                    rest[edge.node].position=gpuVector(bulletVector(rest[a].position,1)+edge.delta,1);
                    visited[edge.node]=true;pending.push(edge.node);
                }
            }
        }
        std::vector<btGpuXpbdTet> tets;
        {
            size_t total=0;
            for(auto* body:bodies) total+=size_t(body->m_tetras.size());
            tets.reserve(total);
        }
        for(int b=0;b<int(bodies.size());++b)
        {
            const auto* body=bodies[b];const auto* material=materials[b];
            const btScalar mu=material->m_mu,lambda=material->m_lambda;
            for(int i=0;i<body->m_tetras.size();++i)
            {
                const auto& source=body->m_tetras[i];btGpuXpbdTet tet{};
                for(int j=0;j<4;++j) tet.nodes[j]=offsets[b]+int(source.m_n[j]-&body->m_nodes[0]);
                for(int c=0;c<3;++c) for(int r=0;r<3;++r) tet.inverseRest[3*c+r]=double(source.m_Dm_inverse[r][c]/units);
                tet.volume=double(source.m_element_measure*units*units*units);
                tet.young=double(mu*(3*lambda+2*mu)/((lambda+mu)*units));tet.poisson=double(lambda/(2*(lambda+mu)));
                tet.damping=double(material->m_damping_beta);tets.push_back(tet);
            }
        }
        if(!cache.checked(api->upload(state,int(rest.size()),rest.data(),int(tets.size()),tets.data()))||
           !cache.checked(api->updateNodes(state,int(nodes.size()),nodes.data()))) { fail(cache.error);return; }
        if(!cache.checked(api->rigids(state,int(rigidStates.size()),rigidStates.data()))) {fail(cache.error);return;}
        cache.hasTargets=false;
        for(int b=0;b<int(bodies.size());++b)
        {
            auto* body=bodies[b];auto* shape=body->getCollisionShape();
            if(body->getCollisionShapeVertexToSimTetra())
            {
                if(shape->getShapeType()!=GIMPACT_SHAPE_PROXYTYPE||static_cast<btGImpactShapeInterface*>(shape)->getGImpactShapeType()!=CONST_GIMPACT_TRIMESH_SHAPE)
                    { fail("GPU XPBD mapped collision surface requires a GImpact triangle mesh");return; }
                const int firstTriangle=int(cache.triangles.size());
                if(!cache.mesh(static_cast<btGImpactMeshShape*>(shape),body,offsets[b],body->getWorldTransform(),units,owners[b])) { fail(cache.error);return; }
                cache.boundarySamples(body,offsets[b],owners[b],rest,firstTriangle);
            }
            else cache.boundary(body,offsets[b],owners[b]);
        }
        for(int i=0;i<m_collisionObjects.size();++i) if(m_collisionObjects[i]->isStaticObject()&&!btRigidBody::upcast(m_collisionObjects[i])&&std::find(bodies.begin(),bodies.end(),m_collisionObjects[i])==bodies.end())
            if(!cache.obstacle(m_collisionObjects[i]->getCollisionShape(),m_collisionObjects[i]->getWorldTransform(),units,i)) { fail(cache.error);return; }
        for(int r=0;r<int(rigidBodies.size());++r)
        {
            const int first=int(cache.vertices.size());auto* rigid=rigidBodies[r];
            if(!cache.obstacle(rigid->getCollisionShape(),rigid->getWorldTransform(),units,m_collisionObjects.findLinearSearch(rigid))) {fail(cache.error);return;}
            for(int v=first;v<int(cache.vertices.size());++v)
            {
                auto& vertex=cache.vertices[v];
                vertex.offset=gpuVector(rigid->getWorldTransform().invXform(bulletVector(vertex.offset,units)+cache.origin),units);
                vertex.nodes[0]=-2-r;
            }
        }
        if(!cache.triangles.empty()&&!cache.checked(api->surface(state,int(cache.vertices.size()),cache.vertices.data(),int(cache.triangles.size()),cache.triangles.data(),margin,0)))
            { fail(cache.error);return; }
        if(!cache.checked(api->friction(state,int(friction.size()),friction.data()))) { fail(cache.error);return; }
        cache.key.swap(key);cache.accepted=nodes;
    }
    else if(cache.accepted.size()!=nodes.size()||std::memcmp(nodes.data(),cache.accepted.data(),nodes.size()*sizeof(nodes[0]))!=0)
    {
        if(cache.hasTargets)
        {
            if(!cache.checked(api->targets(state,0,nullptr))) { fail(cache.error);return; }
            cache.hasTargets=false;
        }
        if(!cache.checked(api->updateNodes(state,int(nodes.size()),nodes.data()))) { fail(cache.error);return; }
    }
    if(!cache.checked(api->updateRigids(state,int(rigidStates.size()),rigidStates.data()))) {fail(cache.error);return;}
    if(selfBodies!=cache.selfBodies)
    {
        if(!cache.checked(api->selfCollision(state,int(selfBodies.size()),selfBodies.data()))) {fail(cache.error);return;}
        cache.selfBodies=selfBodies;
    }
    if(joints.size()!=cache.joints.size()||(!joints.empty()&&std::memcmp(joints.data(),cache.joints.data(),joints.size()*sizeof(joints[0]))))
    {
        if(!cache.checked(api->joints(state,int(joints.size()),joints.data()))) {fail(cache.error);return;}
        cache.joints=joints;
    }
    if(attachments.size()!=cache.attachments.size()||(!attachments.empty()&&std::memcmp(attachments.data(),cache.attachments.data(),attachments.size()*sizeof(attachments[0]))))
    {
        if(!cache.checked(api->attachments(state,int(attachments.size()),attachments.data()))) {fail(cache.error);return;}
        cache.attachments=attachments;
    }
    std::vector<std::uint64_t> filterKey;
    filterKey.reserve(cache.filterKey.size());
    std::vector<btGpuXpbdBodyFilter> filters(m_collisionObjects.size());
    filterKey.push_back(m_collisionObjects.size());
    bool cacheable=true;
    for(int i=0;i<m_collisionObjects.size();++i)
    {
        const auto* body=m_collisionObjects[i];const auto* proxy=body->getBroadphaseHandle();
        if(proxy) filters[i]={proxy->m_collisionFilterGroup,proxy->m_collisionFilterMask};
        filterKey.push_back(reinterpret_cast<std::uintptr_t>(body));
        filterKey.push_back(proxy!=nullptr);
        filterKey.push_back(filters[i].group);filterKey.push_back(filters[i].mask);
        const auto lengthIndex=filterKey.size();filterKey.push_back(0);
        cacheable=body->appendCollisionFilterCacheKey(filterKey)&&cacheable;
        filterKey[lengthIndex]=filterKey.size()-lengthIndex-1;
    }
    // Recheck after collision callbacks too: they can end tolerance or change ignore rules before the solve.
    if(!cacheable||!cache.filterCacheValid||cache.filterKey!=filterKey)
    {
        cache.filterCacheValid=false;
        // This fork permits custom collision filters without enabling Bullet's ignore-list dispatch.
        const auto ignores=[](btCollisionObject* first,const btCollisionObject* second)
        {
            for(int i=0;i<first->getNumObjectsWithoutCollision();++i)
                if(first->getObjectWithoutCollision(i)==second) return true;
            return false;
        };
        std::vector<btGpuXpbdDisabledPair> disabled;
        std::vector<btGpuXpbdNotificationPair> notifications;
        // Keep broadphase masks compact instead of materializing every rejected object pair.
        std::map<std::pair<int,int>,std::vector<int>> filterGroups;
        for(int i=0;i<m_collisionObjects.size();++i)
        {
            const auto* proxy=m_collisionObjects[i]->getBroadphaseHandle();
            if(!proxy) continue;
            filterGroups[{filters[i].group,filters[i].mask}].push_back(i);
        }
        if(!cache.checked(api->bodyFilters(state,int(filters.size()),filters.data()))) {fail(cache.error);return;}
        for(auto ga=filterGroups.begin();ga!=filterGroups.end();++ga)
        for(auto gb=ga;gb!=filterGroups.end();++gb)
        {
            if(!(ga->first.first&gb->first.second)||!(gb->first.first&ga->first.second)) continue;
            for(size_t ia=0;ia<ga->second.size();++ia)
            for(size_t ib=(ga==gb?ia+1:0);ib<gb->second.size();++ib)
            {
                int a=ga->second[ia],b=gb->second[ib];if(a>b) std::swap(a,b);
                auto* first=m_collisionObjects[a];auto* second=m_collisionObjects[b];
                const bool excluded=ignores(first,second)||ignores(second,first)||!first->checkCollideWith(second)||!second->checkCollideWith(first);
                const bool tolerated=first->isToleratingInitialCollisionsAll()||second->isToleratingInitialCollisionsAll()||
                    first->checkIsTolerated(second)||second->checkIsTolerated(first);
                const bool notification=!first->hasContactResponse()||!second->hasContactResponse();
                if(excluded||notification||tolerated) disabled.push_back({a,b});
                if(!excluded&&(notification||tolerated)) notifications.push_back({a,b,(((first->getCollisionFlags()|second->getCollisionFlags())&btCollisionObject::CF_FIND_ONLY_FIRST_TOUCH)?1:0)|(tolerated?2:0)});
            }
        }
        // Stable ordering makes unchanged custom exclusions cheap to recognize.
        std::sort(disabled.begin(),disabled.end(),[](const auto& a,const auto& b){return std::tie(a.bodyA,a.bodyB)<std::tie(b.bodyA,b.bodyB);});
        std::sort(notifications.begin(),notifications.end(),[](const auto& a,const auto& b){return std::tie(a.bodyA,a.bodyB)<std::tie(b.bodyA,b.bodyB);});
        if(disabled.size()!=cache.disabled.size()||(!disabled.empty()&&std::memcmp(disabled.data(),cache.disabled.data(),disabled.size()*sizeof(disabled[0]))!=0))
        {
            if(!cache.checked(api->disabledPairs(state,int(disabled.size()),disabled.data()))) { fail(cache.error);return; }
            cache.disabled=disabled;
        }
        cache.notifications=std::move(notifications);
        cache.filterKey=std::move(filterKey);cache.filterCacheValid=cacheable;
    }
    const auto& notifications=cache.notifications;
    if(phase==0)
    {
        cache.clearContacts();
        auto* dispatcher=getDispatcher();
        dispatcher->clearInitialCollisionParticipants();
        for(int i=0;i<dispatcher->getNumManifolds();++i) dispatcher->clearManifold(dispatcher->getManifoldByIndexInternal(i));
        int count=0;
        if(!cache.checked(api->contacts(state,int(notifications.size()),notifications.data(),&count))) {fail(cache.error);return;}
        std::vector<btGpuXpbdContactReport> contacts(count);
        if(!cache.checked(api->downloadContacts(state,count,contacts.data()))) {fail(cache.error);return;}
        std::map<std::pair<int,int>,btPersistentManifold*> pairs;
        for(const auto& contact:contacts)
        {
            if(contact.bodyA<0||contact.bodyA>=m_collisionObjects.size()||contact.bodyB<0||contact.bodyB>=m_collisionObjects.size())
                {fail("Invalid GPU callback body ID");return;}
            auto* a=m_collisionObjects[contact.bodyA];auto* b=m_collisionObjects[contact.bodyB];
            const bool tolerated=a->isToleratingInitialCollisionsAll()||b->isToleratingInitialCollisionsAll()||a->checkIsTolerated(b)||b->checkIsTolerated(a);
            if(tolerated&&a->hasContactResponse()&&b->hasContactResponse())
            {
                dispatcher->addInitialCollisionParticipant({a,b});
                if(dispatcher->reportToleratedContacts)
                    dispatcher->toleratedContacts.emplace(std::make_pair(a,b),btDispatcher::ToleratedContact{
                        bulletVector(contact.pointA,units)+cache.origin,bulletVector(contact.normal,1),contact.indexA,contact.indexB});
                continue;
            }
            auto& manifold=pairs[{contact.bodyA,contact.bodyB}];
            if(!manifold)
            {
                manifold=dispatcher->getNewManifold(a,b);
                if(!manifold) {fail("Unable to allocate GPU callback manifold");return;}
                cache.manifolds.push_back(manifold);
            }
            const auto pa=bulletVector(contact.pointA,units)+cache.origin,pb=bulletVector(contact.pointB,units)+cache.origin;
            const btScalar distance=btScalar(contact.distance)/units;
            btManifoldPoint point(a->getWorldTransform().invXform(pa),b->getWorldTransform().invXform(pb),bulletVector(contact.normal,1),distance,distance);
            point.m_positionWorldOnA=pa;point.m_positionWorldOnB=pb;
            point.m_partId0=contact.partA;point.m_index0=contact.indexA;point.m_partId1=contact.partB;point.m_index1=contact.indexB;
            if(distance<0) point.m_contactPointFlags|=BT_CONTACT_FLAG_PENETRATING;
            manifold->addManifoldPoint(point);
        }
        if(queryOnly) {m_gpuXpbdTgsError.clear();return;}
        if(m_internalPostDiscreteCollisionDetectionTickCallback) (*m_internalPostDiscreteCollisionDetectionTickCallback)(this,timeStep);
        if(m_solverCallback) (*m_solverCallback)(m_internalTime+timeStep,this);
        // Repack inputs after callbacks: grab gains, forces, filters and frozen nodes can change here.
        continue;
    }
    // Speed and forces (gravity included) and mouse springs move parts. That only matters for a part with an obstacle
    // within its reach this step, or, for self-collision, for motion of its nodes relative to each other.
    const double stepSquared=double(timeStep)*double(timeStep);
    auto& nodeMotion=cache.nodeMotion;nodeMotion.assign(nodes.size(),btGpuXpbdVec{0,0,0});
    for(size_t n=0;n<nodes.size();++n)
    {
        const double scale=nodes[n].inverseMass*stepSquared;
        if(nodes[n].inverseMass>0) nodeMotion[n]={forces[n].x*scale,forces[n].y*scale,forces[n].z*scale};
    }
    for(const auto& spring:springs)
    {
        // The implicit spring never carries a node past its target: a target within the bound needs no substeps,
        // and a farther one moves the node at most to the target within the step.
        const auto& node=nodes[spring.node];
        const btGpuXpbdVec toTarget{spring.target.x-node.position.x,spring.target.y-node.position.y,spring.target.z-node.position.z};
        const double distance=vectorLength(toTarget);
        if(node.inverseMass<=0||distance<=.5*margin) continue;
        const double scale=std::min(std::min(spring.stiffness*distance,spring.maxForce)*node.inverseMass*stepSquared,distance)/distance;
        auto& motion=nodeMotion[spring.node];
        motion={motion.x+toTarget.x*scale,motion.y+toTarget.y*scale,motion.z+toTarget.z*scale};
    }
    // Attachments and joints pass a force on within the same substep, so connected parts are judged as one group:
    // soft body b is part b, dynamic rigid r is part bodies.size()+r.
    struct Part { int object=-1;double motion=0,travel=0;btVector3 lower,upper; };
    std::vector<Part> parts(bodies.size()+rigidStates.size());
    std::vector<int> group(parts.size());
    for(size_t p=0;p<group.size();++p) group[p]=int(p);
    const auto root=[&](int p){while(group[p]!=p) p=group[p]=group[group[p]];return p;};
    const auto partOfNode=[&](int node){return int(std::upper_bound(offsets.begin(),offsets.end(),node)-offsets.begin())-1;};
    const auto partOfEndpoint=[&](const btGpuXpbdEndpoint& e)
    {
        if(e.rigid>=0) return rigidStates[e.rigid].inverseMass>0?int(bodies.size())+e.rigid:-1;
        return e.nodes[0]>=0?partOfNode(e.nodes[0]):-1;
    };
    const auto join=[&](int a,int b){if(a>=0&&b>=0) group[root(a)]=root(b);};
    for(const auto& link:attachments) join(partOfEndpoint(link.a),partOfEndpoint(link.b));
    for(const auto& joint:joints)
        if(joint.bodies[0]>=0&&joint.bodies[1]>=0&&rigidStates[joint.bodies[0]].inverseMass>0&&rigidStates[joint.bodies[1]].inverseMass>0)
            join(int(bodies.size())+joint.bodies[0],int(bodies.size())+joint.bodies[1]);
    const btScalar toWorld=btScalar(1)/units;
    double forceMotion=0,speedMotion=0;
    for(size_t b=0;b<bodies.size();++b)
    {
        auto& part=parts[b];part.object=owners[b];
        const int first=offsets[b],end=first+int(bodies[b]->m_nodes.size());
        double speed=0;btGpuXpbdVec mean{0,0,0},meanVelocity{0,0,0};int moving=0;
        part.lower=btVector3(BT_LARGE_FLOAT,BT_LARGE_FLOAT,BT_LARGE_FLOAT);part.upper=-part.lower;
        for(int n=first;n<end;++n)
        {
            const btVector3 position(btScalar(nodes[n].position.x),btScalar(nodes[n].position.y),btScalar(nodes[n].position.z));
            part.lower.setMin(position);part.upper.setMax(position);
            if(nodes[n].inverseMass<=0) continue;
            part.motion=std::max(part.motion,vectorLength(nodeMotion[n]));speed=std::max(speed,vectorLength(nodes[n].velocity));
            mean={mean.x+nodeMotion[n].x,mean.y+nodeMotion[n].y,mean.z+nodeMotion[n].z};++moving;
            const auto& v=nodes[n].velocity;meanVelocity={meanVelocity.x+v.x,meanVelocity.y+v.y,meanVelocity.z+v.z};
        }
        part.lower=part.lower*toWorld+cache.origin;part.upper=part.upper*toWorld+cache.origin;
        part.travel=speed*timeStep;
        if(moving&&std::find(selfBodies.begin(),selfBodies.end(),owners[b])!=selfBodies.end())
        {
            // A body can fold into itself: two of its nodes approach each other by at most twice the largest deviation from the mean motion.
            mean={mean.x/moving,mean.y/moving,mean.z/moving};
            meanVelocity={meanVelocity.x/moving,meanVelocity.y/moving,meanVelocity.z/moving};
            for(int n=first;n<end;++n) if(nodes[n].inverseMass>0)
            {
                const auto& v=nodes[n].velocity;
                forceMotion=std::max(forceMotion,2*vectorLength({nodeMotion[n].x-mean.x,nodeMotion[n].y-mean.y,nodeMotion[n].z-mean.z}));
                speedMotion=std::max(speedMotion,2*vectorLength({v.x-meanVelocity.x,v.y-meanVelocity.y,v.z-meanVelocity.z})*timeStep);
            }
        }
    }
    for(size_t r=0;r<rigidStates.size();++r)
    {
        const auto& rigid=rigidStates[r];
        if(rigid.inverseMass<=0) continue;
        auto& part=parts[bodies.size()+r];part.object=m_collisionObjects.findLinearSearch(rigidBodies[r]);
        part.motion=vectorLength(rigid.force)*rigid.inverseMass*stepSquared;
        rigidBodies[r]->getAabb(part.lower,part.upper);
        // Its fastest point: the center of mass speed plus the rotation at the bounds' farthest corner.
        const btVector3 center=rigidBodies[r]->getCenterOfMassPosition();
        const double radius=double(((part.upper-part.lower)*btScalar(.5)).length()+((part.upper+part.lower)*btScalar(.5)-center).length())*units;
        part.travel=(vectorLength(rigid.linearVelocity)+vectorLength(rigid.angularVelocity)*radius)*timeStep;
    }
    // A group's force reaches all its parts within the step, so each part counts with the group's largest motion.
    std::vector<double> groupMotion(parts.size(),0.);
    for(size_t p=0;p<parts.size();++p) if(parts[p].object>=0) groupMotion[root(int(p))]=std::max(groupMotion[root(int(p))],parts[p].motion);
    std::vector<int> members;
    std::vector<std::pair<btVector3,btVector3>> bounds;
    for(size_t p=0;p<parts.size();++p)
    {
        const double motion=groupMotion[root(int(p))],travel=parts[p].travel;
        if(parts[p].object<0||(motion<=forceMotion&&travel<=speedMotion)) continue;
        if(bounds.empty())
        {
            bounds.resize(m_collisionObjects.size());
            for(int i=0;i<m_collisionObjects.size();++i)
                m_collisionObjects[i]->getCollisionShape()->getAabb(m_collisionObjects[i]->getWorldTransform(),bounds[i].first,bounds[i].second);
            // Soft bodies from the nodes being simulated: their collision shape's bounds can lag behind.
            for(size_t b=0;b<bodies.size();++b) bounds[owners[b]]={parts[b].lower,parts[b].upper};
        }
        members.clear();
        for(size_t q=0;q<parts.size();++q) if(parts[q].object>=0&&root(int(q))==root(int(p))) members.push_back(parts[q].object);
        const btScalar reach=btScalar(travel+motion+margin)*toWorld;
        const btVector3 grow(reach,reach,reach);
        if(!cache.obstacleInReach(m_collisionObjects,filters,bounds,members,parts[p].object,parts[p].lower-grow,parts[p].upper+grow)) continue;
        forceMotion=std::max(forceMotion,motion);speedMotion=std::max(speedMotion,travel);
    }
    // TEMPORARY SWITCH: measured substeps; speed no longer raises them, a step that penetrates too deep is repeated with more.
    // BT_GPU_XPBD_PENETRATION_TOLERANCE, default 0.1; 0 turns them off.
    static const double penetrationTolerance=[]{const char* v=std::getenv("BT_GPU_XPBD_PENETRATION_TOLERANCE");return v?std::atof(v):.1;}();
    // TEMPORARY SWITCH: with measured substeps, also ignore the force bound.
    static const bool measuredOnly=std::getenv("BT_GPU_XPBD_MEASURED_ONLY")!=nullptr;
    // TEMPORARY SWITCH: the motion limit keeps fast surfaces out of what they could cross, so speed needs fewer substeps:
    // BT_GPU_XPBD_LIMIT_APPROACH scene units per substep (default 1, ten times automaticSubstepApproach; 0 ignores speed).
    static const double limitSpeedScale=[]{
        const char* limit=std::getenv("BT_GPU_XPBD_MOTION_LIMIT");if(limit&&std::atoi(limit)!=1) return 1.;
        const char* v=std::getenv("BT_GPU_XPBD_LIMIT_APPROACH");const double approach=v?std::atof(v):1.;
        return approach>0?automaticSubstepApproach/approach:0.;}();
    // TEMPORARY SWITCH: BT_GPU_XPBD_FORCE_ALLOWANCE, force motion per substep in scene units for measured substeps (default 1;
    // 0 is half the margin). Contacts no longer need the small default with the motion limit, but the solve still needs a few for the mouse.
    static const double forceAllowance=[]{const char* v=std::getenv("BT_GPU_XPBD_FORCE_ALLOWANCE");return v?std::max(std::atof(v),0.):1.;}();
    const auto [automaticSubsteps,requiredSubsteps]=penetrationTolerance>0?
        cache.chooseMeasuredSubsteps(measuredOnly?0.:forceMotion,forceAllowance>0?2*forceAllowance*double(units):double(margin)):
        cache.chooseSubsteps(forceMotion,speedMotion*limitSpeedScale,margin);
    m_gpuXpbdTgsSubstepsUsed=std::max(m_gpuXpbdTgsSubsteps,automaticSubsteps);
    m_gpuXpbdTgsSubstepLimitReached=requiredSubsteps>m_gpuXpbdTgsSubstepsUsed;
    m_gpuXpbdTgsContactSweep=btScalar(speedMotion/m_gpuXpbdTgsSubstepsUsed)/units;
    btGpuXpbdStep config={double(timeStep),m_gpuXpbdTgsSubstepsUsed,{0,0,0},0,0,m_gpuXpbdTgsIterations,0,0,1,m_gpuXpbdTgsMaterialMode};
    if(m_gpuXpbdTgsSettlingBody)
    {
        auto found=std::find(bodies.begin(),bodies.end(),m_gpuXpbdTgsSettlingBody);
        if(found==bodies.end()) { fail("GPU XPBD settling body is no longer available");return; }
        config.settlingBegin=offsets[found-bodies.begin()];
        config.settlingEnd=config.settlingBegin+m_gpuXpbdTgsSettlingBody->m_nodes.size();
        config.settlingSpeed=double(m_gpuXpbdTgsSettlingSpeed*units);config.settlingDamping=double(m_gpuXpbdTgsSettlingDamping);
    }
    if(!cache.checked(api->targets(state,int(targets.size()),targets.data()))) { fail(cache.error);return; }
    cache.hasTargets=!targets.empty();
    if(!cache.checked(api->springs(state,int(springs.size()),springs.data()))) { fail(cache.error);return; }
    if(!cache.checked(api->enableContactImpulses(state,m_gpuXpbdTgsReportImpulses))) { fail(cache.error);return; }
    if(!cache.checked(api->forces(state,int(forces.size()),forces.data()))) { fail(cache.error);return; }
    for(;;)
    {
        const bool canRaise=m_gpuXpbdTgsSubstepsUsed<automaticSubstepLevels[std::size(automaticSubstepLevels)-1];
        config.penetrationTolerance=canRaise?penetrationTolerance:-penetrationTolerance;
        const int result=api->step(state,&config);
        if(!cache.checked(result)) { fail(cache.error);return; }
        if(result!=2) break;
        m_gpuXpbdTgsSubstepsUsed=std::max(m_gpuXpbdTgsSubsteps,cache.raiseMeasuredSubsteps());
        config.substeps=m_gpuXpbdTgsSubstepsUsed;
        m_gpuXpbdTgsContactSweep=btScalar(speedMotion/m_gpuXpbdTgsSubstepsUsed)/units;
    }
    if(!cache.checked(api->download(state,int(nodes.size()),nodes.data()))) { fail(cache.error);return; }
    if(!cache.checked(api->downloadRigids(state,int(rigidStates.size()),rigidStates.data()))) {fail(cache.error);return;}
    for(int r=0;r<int(rigidBodies.size());++r)
    {
        auto* rigid=rigidBodies[r];const auto& result=rigidStates[r];
        if(rigid->isStaticOrKinematicObject()) {updateSingleAabb(rigid);continue;}
        btTransform transform(btQuaternion(result.orientation[0],result.orientation[1],result.orientation[2],result.orientation[3]),bulletVector(result.position,units)+cache.origin);
        rigid->setCenterOfMassTransform(transform);rigid->setInterpolationWorldTransform(transform);
        rigid->setLinearVelocity(bulletVector(result.linearVelocity,units));rigid->setAngularVelocity(bulletVector(result.angularVelocity,1));
        rigid->activate();updateSingleAabb(rigid);
    }
    if(m_gpuXpbdTgsReportImpulses)
    {
        int count=0;
        if(!api->contactImpulses(state,&count,nullptr,0)) m_gpuXpbdTgsImpulseError=api->error(state);
        else
        {
            std::vector<btGpuXpbdContactImpulse> reports(count);
            if(!api->contactImpulses(state,&count,reports.data(),count)) m_gpuXpbdTgsImpulseError=api->error(state);
            else for(const auto& report:reports)
            {
                const auto& c=report.contact;
                if(c.bodyA<0||c.bodyA>=m_collisionObjects.size()||c.bodyB<0||c.bodyB>=m_collisionObjects.size()) continue;
                m_gpuXpbdTgsContactImpulses.push_back({m_collisionObjects[c.bodyA],m_collisionObjects[c.bodyB],c.indexA,c.indexB,
                    bulletVector(c.pointA,units)+cache.origin,bulletVector(c.pointB,units)+cache.origin,
                    bulletVector(c.normal,1),btScalar(report.impulse)/units});
            }
        }
    }
    cache.accepted=nodes;
    // Target kernels pin their nodes, but subsequent host comparisons use the original effective masses.
    for(int n=0;n<int(nodes.size());++n)
    {
        cache.accepted[n].inverseMass=inverseMasses[n];
        if(inverseMasses[n]<=0) cache.accepted[n].velocity={0,0,0};
    }
    for(int b=0;b<int(bodies.size());++b)
    {
        auto* body=bodies[b];
        for(int n=0;n<body->m_nodes.size();++n)
        {
            auto& node=body->m_nodes[n];const auto& result=nodes[offsets[b]+n];
            node.m_x=bulletVector(result.position,units)+cache.origin;node.m_q=node.m_x;
            node.m_v=bulletVector(result.velocity,units);node.m_vn=node.m_v;node.m_splitv.setZero();node.m_f.setZero();
            auto& accepted=cache.accepted[offsets[b]+n];
            accepted.position=gpuVector(node.m_x-cache.origin,units);
            accepted.velocity=gpuVector(accepted.inverseMass>0?node.m_v:btVector3(0,0,0),units);
        }
        // Only the host display and broadphase mirror need refreshing here.
        body->updateNormals();body->updateBounds();updateSingleAabb(body);
    }
    m_gpuXpbdTgsError.clear();m_internalTime+=timeStep;m_solverInfo.m_timeStep=timeStep;m_dispatchInfo.m_timeStep=timeStep;
    if(m_solverCallback) (*m_solverCallback)(m_internalTime,this);
    btMultiBodyDynamicsWorld::updateActions(timeStep);
    for(int i=0;i<m_constraints.size();++i)
        if(m_constraints[i]->getConstraintType()==D6_SPRING_2_CONSTRAINT_TYPE)
            static_cast<btGeneric6DofSpring2Constraint*>(m_constraints[i])->calculateTransforms();
    if(m_internalTickCallback) (*m_internalTickCallback)(this,timeStep);
    ++m_executed_step_counter;m_dispatchInfo.m_stepCounter=m_executed_step_counter;
    }
}
