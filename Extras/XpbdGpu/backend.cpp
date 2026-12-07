#include "device_types.h"
#include "xpbd_ptx.h"
#include <cuda.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdlib>
#include <functional>
#include <numeric>
#include <string>
#include <vector>
#include <array>
#include <map>
#include <cstdarg>
#include <cstdio>
#include <limits>
#include <set>
#include <unordered_map>
#include <unordered_set>

namespace
{
// Temporary penetration diagnostics: host mirror of the kernels' Contact and small helpers.
struct DiagnosticContact { int vertex,triangle;gpu::btGpuXpbdVec bary,normal;int triangleA;gpu::btGpuXpbdVec baryA;gpu::btGpuXpbdSurfaceVertex simA,simB;float bias;int prepared;float impulse;int state;gpu::btGpuXpbdVec tangentImpulse;float friction; };
static_assert(sizeof(DiagnosticContact)==176,"Diagnostic contact mirror");
gpu::btGpuXpbdVec diagnosticSub(gpu::btGpuXpbdVec a,gpu::btGpuXpbdVec b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
float diagnosticDot(gpu::btGpuXpbdVec a,gpu::btGpuXpbdVec b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
float diagnosticLength(gpu::btGpuXpbdVec a) { return std::sqrt(diagnosticDot(a,a)); }
std::string diagnosticFormat(const char* format,...)
{
    char buffer[1024];va_list args;va_start(args,format);std::vsnprintf(buffer,sizeof(buffer),format,args);va_end(args);return buffer;
}
// Experimental contact stage tuning, read once per backend instance.
float environmentValue(const char* name,float fallback,float minimum,float maximum)
{
    const char* value=std::getenv(name);if(!value) return fallback;
    char* end=nullptr;const float parsed=std::strtof(value,&end);
    return end!=value&&std::isfinite(parsed)?std::clamp(parsed,minimum,maximum):fallback;
}
struct State
{
    // BT_GPU_XPBD_CONTACT_PASSES repeats the position contact solve per iteration; BT_GPU_XPBD_CONTACT_RELAXATION scales its impulses.
    int contactPasses=int(environmentValue("BT_GPU_XPBD_CONTACT_PASSES",1,1,32));
    float contactRelaxation=environmentValue("BT_GPU_XPBD_CONTACT_RELAXATION",1,.1f,4);
    CUcontext context=nullptr;
    CUmodule module=nullptr;
    CUstream stream=nullptr;
    CUgraph graph=nullptr;
    CUgraphExec graphExec=nullptr;
    void* graphProgressUser=nullptr;
    void (*graphProgressCallback)(void*,int)=nullptr;
    gpu::btGpuXpbdStep graphConfig={};
    bool contactsReady=false;
    std::vector<gpu::btGpuXpbdNode> contactNodes;
    std::vector<gpu::btGpuXpbdRigid> contactRigids;
    CUfunction predict=nullptr,solve=nullptr,settle=nullptr,damp=nullptr;
    bool hasMaterialDamping=false;
    CUfunction predictRigids=nullptr,solveAttachments=nullptr,solveAttachmentColors=nullptr,solveRigidAnchorGroups=nullptr,checkRigids=nullptr,bindRigids=nullptr,applyRigidContacts=nullptr;
    CUdeviceptr rigids=0,acceptedRigids=0,attachments=0,startRigids=0,rigidImpulse=0,rigidTorqueImpulse=0,rigidReferences=0;
    int rigidCount=0;
    std::vector<int> attachmentBatches;
    // Sweep order (forward, then backward) as device (begin,count) pairs; host runs of small colors share one launch.
    struct AttachmentRun { int first,end;bool packed; };
    CUdeviceptr attachmentSchedule=0;std::vector<int> attachmentScheduleHost;std::vector<AttachmentRun> attachmentRuns;
    size_t attachmentForwardRuns=0;
    void clearAttachmentSchedule() { if(attachmentSchedule) cuMemFree(attachmentSchedule);attachmentSchedule=0;attachmentScheduleHost.clear();attachmentRuns.clear();attachmentForwardRuns=0; }
    // Anchors on a heavily anchored rigid, solved as one block per rigid: (begin,count,rigid,0) per group.
    CUdeviceptr rigidGroupAnchors=0,rigidGroups=0;std::vector<std::array<int,4>> rigidGroupsHost;
    void clearRigidGroups() { for(auto p:{rigidGroupAnchors,rigidGroups}) if(p) cuMemFree(p);rigidGroupAnchors=rigidGroups=0;rigidGroupsHost.clear(); }
    CUfunction solveJoints=nullptr;
    CUdeviceptr joints=0;
    std::vector<int> jointBatches;
    CUfunction dampFast=nullptr,solveFast=nullptr,initializeCopies=nullptr,averageCopies=nullptr;
    CUdeviceptr copies=0,copyActive=0,fastTets=0,rotations=0,acceptedRotations=0;
    int copyLanes=0;
    std::vector<int> fastBatches;
    CUfunction speculate=nullptr;
    // Per surface vertex: its predicted displacement during one substep; sweeps its contact search.
    CUdeviceptr motion=0;
    float speculativeDt=0;gpu::btGpuXpbdVec speculativeGravity={0,0,0};
    CUfunction skin=nullptr,refit=nullptr,discoverContacts=nullptr,countContacts=nullptr,solveContacts=nullptr,applyContacts=nullptr,embed=nullptr;
    CUfunction startDrive=nullptr,drive=nullptr,releaseDrive=nullptr;
    CUfunction applyContactVelocities=nullptr;
    CUfunction discoverTriangleContacts=nullptr;
    CUfunction prepareContacts=nullptr;
    CUfunction refineTriangleContacts=nullptr,completeTriangleContacts=nullptr;
    CUfunction discoverVolumeContacts=nullptr;
    CUdeviceptr volumeBodies=0;
    int volumeCount=0;
    CUdeviceptr tetBodies=0;
    CUdeviceptr remapOffsets=0,remapTets=0;
    std::vector<gpu::btGpuXpbdNode> restNodes;
    CUdeviceptr incident=0,vertexTriangles=0;
    CUfunction reportContacts=nullptr,reportNotifications=nullptr,finishNotifications=nullptr,resetBodyBounds=nullptr,bodyBounds=nullptr;
    CUdeviceptr bodyBoundJobs=0,bodyBoxes=0;int bodyBoundJobCount=0,bodyBoxCount=0;
    CUfunction accumulateContactImpulses=nullptr,finishContactImpulses=nullptr;
    CUdeviceptr impulseKeys=0,impulseSums=0,impulseReports=0,impulseCount=0,impulseOverflow=0;
    bool impulseReporting=false;
    int impulseCapacity=0,lastImpulseCount=0,lastImpulseOverflow=0;
    CUdeviceptr reports=0,reportCount=0,notificationPairs=0,notificationWinners=0,notificationJobs=0;
    size_t notificationJobCapacity=0;
    std::map<int,std::pair<int,int>> notificationTriangleRanges;
    int notificationCapacity=0,lastReportCount=0;
    CUdeviceptr targets=0,driveStart=0,inverseMasses=0;
    std::vector<int> targetIds;
    int targetCount=0;
    CUdeviceptr springs=0;
    int springCount=0;
    CUdeviceptr nodes=0,tets=0,forces=0,failure=0;
    CUdeviceptr acceptedNodes=0;
    CUdeviceptr bodyFilters=0;
    std::vector<gpu::btGpuXpbdBodyFilter> hostBodyFilters;
    int bodyFilterCount=0;
    CUdeviceptr disabledPairs=0;
    int disabledPairCount=0;
    CUdeviceptr selfBodies=0;
    int selfBodyCount=0;
    CUdeviceptr friction=0;
    int frictionCount=0;
    CUdeviceptr accumulated=0;
    CUdeviceptr maps=0,positions=0,triangles=0,tree=0,leaves=0,boxes=0,ready=0,corrections=0;
    CUdeviceptr contactCache=0,contactCount=0,references=0;
    int contactCapacity=1048576;
    int count=0;
    int vertexCount=0,triangleCount=0,treeCount=0;
    float margin=0,clearance=0;
    // Temporary penetration diagnostics, returned by btGpuXpbdTgsTakeDiagnostics.
    bool diagnosticsEnabled=false;long long diagnosticStep=0;bool diagnosticReused=false;
    CUfunction diagnoseSeparations=nullptr,traceContacts=nullptr;
    // Per-increment contact penetration after each solve stage: (sum, min, count) per slot.
    static constexpr int diagnosticTraceIncrements=64,diagnosticTraceStages=5;
    CUdeviceptr diagnosticTrace=0;bool graphDiagnostics=false;
    std::string diagnostics,takenDiagnostics;
    std::vector<int> diagnosticVertexBodies;std::vector<gpu::btGpuXpbdSurfaceTriangle> diagnosticTriangles;
    std::vector<gpu::btGpuXpbdVec> diagnosticStartPositions;
    // Per surface vertex its mapping; per node the rigid it is attached to, -2 for a soft link, -1 for none.
    std::vector<gpu::btGpuXpbdSurfaceVertex> diagnosticMaps;std::vector<int> diagnosticAttachedTo;
    // Accumulated displacements in the last increment: at its start and after forces, material and contacts.
    static constexpr int diagnosticSnapshotStages=4;
    CUdeviceptr diagnosticSnapshots=0;int diagnosticSnapshotCount=0;
    std::vector<int> batches;
    std::string error;
    bool check(CUresult result)
    {
        if(result==CUDA_SUCCESS) return true;
        const char* message=nullptr;cuGetErrorString(result,&message);
        error=message?message:"CUDA error";return false;
    }
    void clear()
    {
        clearSurface();
        if(joints) cuMemFree(joints);joints=0;jointBatches.clear();
        for(auto p:{rigids,acceptedRigids,attachments,startRigids,rigidImpulse,rigidTorqueImpulse,rigidReferences}) if(p) cuMemFree(p);
        rigids=acceptedRigids=attachments=startRigids=rigidImpulse=rigidTorqueImpulse=rigidReferences=0;rigidCount=0;attachmentBatches.clear();clearAttachmentSchedule();clearRigidGroups();
        for(auto p:{copies,copyActive,fastTets,rotations,acceptedRotations}) if(p) cuMemFree(p);
        copies=copyActive=fastTets=rotations=acceptedRotations=0;copyLanes=0;fastBatches.clear();
        for(auto p:{nodes,tets,forces,failure,targets,driveStart,inverseMasses,accumulated,acceptedNodes,springs,diagnosticTrace,diagnosticSnapshots}) if(p) cuMemFree(p);
        diagnosticTrace=diagnosticSnapshots=0;diagnosticSnapshotCount=0;diagnosticAttachedTo.clear();
        springs=0;springCount=0;
        acceptedNodes=0;
        accumulated=0;
        targets=driveStart=inverseMasses=0;targetCount=0;targetIds.clear();
        nodes=tets=forces=failure=0;count=0;batches.clear();
        restNodes.clear();
    }
    void clearSurface()
    {
        contactsReady=false;contactNodes.clear();contactRigids.clear();
        diagnosticVertexBodies.clear();diagnosticTriangles.clear();diagnosticStartPositions.clear();diagnosticMaps.clear();
        clearGraph();
        for(auto p:{impulseKeys,impulseSums,impulseReports,impulseCount,impulseOverflow}) if(p) cuMemFree(p);
        impulseKeys=impulseSums=impulseReports=impulseCount=impulseOverflow=0;
        impulseReporting=false;impulseCapacity=lastImpulseCount=lastImpulseOverflow=0;
        if(friction) cuMemFree(friction);friction=0;frictionCount=0;
        if(bodyFilters) cuMemFree(bodyFilters);bodyFilters=0;bodyFilterCount=0;hostBodyFilters.clear();
        if(disabledPairs) cuMemFree(disabledPairs);disabledPairs=0;disabledPairCount=0;
        if(selfBodies) cuMemFree(selfBodies);selfBodies=0;selfBodyCount=0;
        if(incident) cuMemFree(incident);incident=0;
        for(auto p:{vertexTriangles,reports,reportCount,notificationPairs,notificationWinners,notificationJobs,bodyBoundJobs,bodyBoxes}) if(p) cuMemFree(p);
        vertexTriangles=reports=reportCount=notificationPairs=notificationWinners=notificationJobs=bodyBoundJobs=bodyBoxes=0;bodyBoundJobCount=bodyBoxCount=0;
        notificationJobCapacity=0;notificationTriangleRanges.clear();
        notificationCapacity=lastReportCount=0;
        if(tetBodies) cuMemFree(tetBodies);tetBodies=0;
        if(remapOffsets) cuMemFree(remapOffsets);remapOffsets=0;
        if(remapTets) cuMemFree(remapTets);remapTets=0;
        if(volumeBodies) cuMemFree(volumeBodies);volumeBodies=0;volumeCount=0;
        for(auto p:{maps,positions,triangles,tree,leaves,boxes,ready,corrections,contactCache,contactCount,references,motion}) if(p) cuMemFree(p);
        contactCache=contactCount=references=motion=0;
        maps=positions=triangles=tree=leaves=boxes=ready=corrections=0;vertexCount=triangleCount=treeCount=0;
    }
    void clearGraph()
    {
        if(graphExec) cuGraphExecDestroy(graphExec);
        if(graph) cuGraphDestroy(graph);
        graphExec=nullptr;graph=nullptr;
    }
    bool copy(CUdeviceptr& p,const void* source,size_t size)
    {
        return !size || (check(cuMemAlloc(&p,size)) && check(cuMemcpyHtoD(p,source,size)));
    }
    bool launch(CUfunction f,int n,void** args)
    {
        return !n || check(cuLaunchKernel(f,(n+127)/128,1,1,128,1,1,0,stream,args,nullptr));
    }
};
thread_local std::string creationError;
struct Current
{
    State& s;bool valid;
    explicit Current(State& state):s(state),valid(s.check(cuCtxPushCurrent(s.context))) {}
    ~Current() { if(valid) { CUcontext previous;cuCtxPopCurrent(&previous); } }
};
void destroy(void* value)
{
    if(!value) return;auto& s=*static_cast<State*>(value);
    if(s.context)
    {
        { Current current(s);if(current.valid) { s.clear();if(s.module) cuModuleUnload(s.module);if(s.stream) cuStreamDestroy(s.stream); } }
        cuDevicePrimaryCtxRelease(0);
    }
    delete &s;
}
void* create()
{
    auto* s=new State;
    if(s->check(cuInit(0)) && s->check(cuDevicePrimaryCtxRetain(&s->context,0)))
    {
        Current current(*s);
        const char* ptx=xpbdPtx;
        if(current.valid && s->check(cuStreamCreate(&s->stream,CU_STREAM_DEFAULT)) && s->check(cuModuleLoadData(&s->module,ptx)) &&
           s->check(cuModuleGetFunction(&s->predict,s->module,"predict")) &&
           s->check(cuModuleGetFunction(&s->solve,s->module,"solveTets")) &&
           s->check(cuModuleGetFunction(&s->predictRigids,s->module,"predictRigids")) &&
           s->check(cuModuleGetFunction(&s->solveAttachments,s->module,"solveAttachments")) &&
           s->check(cuModuleGetFunction(&s->solveAttachmentColors,s->module,"solveAttachmentColors")) &&
           s->check(cuModuleGetFunction(&s->solveRigidAnchorGroups,s->module,"solveRigidAnchorGroups")) &&
           s->check(cuModuleGetFunction(&s->solveJoints,s->module,"solveJoints")) &&
           s->check(cuModuleGetFunction(&s->checkRigids,s->module,"checkRigids")) &&
           s->check(cuModuleGetFunction(&s->bindRigids,s->module,"bindRigids")) &&
           s->check(cuModuleGetFunction(&s->applyRigidContacts,s->module,"applyRigidContacts")) &&
           s->check(cuModuleGetFunction(&s->dampFast,s->module,"dampFastTets")) &&
           s->check(cuModuleGetFunction(&s->solveFast,s->module,"solveFastTets")) &&
           s->check(cuModuleGetFunction(&s->initializeCopies,s->module,"initializeCopies")) &&
           s->check(cuModuleGetFunction(&s->averageCopies,s->module,"averageCopies")) &&
           s->check(cuModuleGetFunction(&s->damp,s->module,"dampTets")) &&
           s->check(cuModuleGetFunction(&s->settle,s->module,"settle")) &&
           s->check(cuModuleGetFunction(&s->skin,s->module,"skin")) &&
           s->check(cuModuleGetFunction(&s->refit,s->module,"refit")) &&
           s->check(cuModuleGetFunction(&s->speculate,s->module,"speculate")) &&
           s->check(cuModuleGetFunction(&s->diagnoseSeparations,s->module,"diagnoseSeparations")) &&
           s->check(cuModuleGetFunction(&s->traceContacts,s->module,"traceContacts")) &&
           s->check(cuModuleGetFunction(&s->discoverContacts,s->module,"discoverContacts")) &&
           s->check(cuModuleGetFunction(&s->reportContacts,s->module,"reportContacts")) &&
           s->check(cuModuleGetFunction(&s->reportNotifications,s->module,"reportNotifications")) &&
           s->check(cuModuleGetFunction(&s->resetBodyBounds,s->module,"resetBodyBounds")) &&
           s->check(cuModuleGetFunction(&s->bodyBounds,s->module,"bodyBounds")) &&
           s->check(cuModuleGetFunction(&s->finishNotifications,s->module,"finishNotifications")) &&
           s->check(cuModuleGetFunction(&s->discoverTriangleContacts,s->module,"discoverTriangleContacts")) &&
           s->check(cuModuleGetFunction(&s->accumulateContactImpulses,s->module,"accumulateContactImpulses")) &&
           s->check(cuModuleGetFunction(&s->finishContactImpulses,s->module,"finishContactImpulses")) &&
           s->check(cuModuleGetFunction(&s->prepareContacts,s->module,"prepareContacts")) &&
           s->check(cuModuleGetFunction(&s->refineTriangleContacts,s->module,"refineTriangleContacts")) &&
           s->check(cuModuleGetFunction(&s->completeTriangleContacts,s->module,"completeTriangleContacts")) &&
           s->check(cuModuleGetFunction(&s->discoverVolumeContacts,s->module,"discoverVolumeContacts")) &&
           s->check(cuModuleGetFunction(&s->countContacts,s->module,"countContacts")) &&
           s->check(cuModuleGetFunction(&s->solveContacts,s->module,"solveContacts")) &&
           s->check(cuModuleGetFunction(&s->applyContacts,s->module,"applyContacts")) &&
           s->check(cuModuleGetFunction(&s->applyContactVelocities,s->module,"applyContactVelocities")) &&
           s->check(cuModuleGetFunction(&s->embed,s->module,"embed")) &&
           s->check(cuModuleGetFunction(&s->startDrive,s->module,"startDrive")) &&
           s->check(cuModuleGetFunction(&s->drive,s->module,"drive")) &&
           s->check(cuModuleGetFunction(&s->releaseDrive,s->module,"releaseDrive"))) return s;
    }
    creationError=s->error;destroy(s);return nullptr;
}
bool finite(gpu::btGpuXpbdVec v) { return std::isfinite(v.x)&&std::isfinite(v.y)&&std::isfinite(v.z); }
bool sameVector(gpu::btGpuXpbdVec a,gpu::btGpuXpbdVec b) { return a.x==b.x&&a.y==b.y&&a.z==b.z; }
int upload(void* value,int count,const gpu::btGpuXpbdNode* nodes,int tetCount,const gpu::btGpuXpbdTet* tets)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count<=0 || tetCount<0 || !nodes || (tetCount && !tets)) { s.error="Invalid mesh counts";return 0; }
    for(int i=0;i<count;++i)
        if(!finite(nodes[i].position)||!finite(nodes[i].positionResidual)||!finite(nodes[i].velocity)||!finite(nodes[i].velocityResidual)||!std::isfinite(nodes[i].inverseMass)||nodes[i].inverseMass<0||
           !std::isfinite(nodes[i].damping)||nodes[i].damping<0) { s.error="Invalid node";return 0; }
    std::vector<std::vector<int>> nodeColors(count),colors;
    for(int i=0;i<tetCount;++i)
    {
        const auto& t=tets[i];
        for(int j=0;j<4;++j)
        {
            if(t.nodes[j]<0||t.nodes[j]>=count) { s.error="Invalid tetrahedron index";return 0; }
            for(int k=0;k<j;++k) if(t.nodes[j]==t.nodes[k]) { s.error="Repeated tetrahedron node";return 0; }
        }
        for(float v:t.inverseRest) if(!std::isfinite(v)) { s.error="Invalid rest matrix";return 0; }
        for(int j=0;j<3;++j) if(!finite(t.restEdges[j])||!finite(t.restEdgeResiduals[j])) {s.error="Invalid rest edges";return 0;}
        if(!std::isfinite(t.volume)||t.volume<=0||!std::isfinite(t.young)||t.young<=0||
           !std::isfinite(t.poisson)||t.poisson<0||t.poisson>=.5f||!std::isfinite(t.damping)||t.damping<0)
        { s.error="Invalid tetrahedron material";return 0; }
        std::vector<bool> used(colors.size(),false);
        for(int node:t.nodes) for(int c:nodeColors[node]) used[c]=true;
        int c=0;while(c<int(used.size())&&used[c]) ++c;
        if(c==int(colors.size())) colors.emplace_back();
        colors[c].push_back(i);for(int node:t.nodes) nodeColors[node].push_back(c);
    }
    s.clear();s.batches.push_back(0);
    s.hasMaterialDamping=false;for(int i=0;i<tetCount;++i) s.hasMaterialDamping|=tets[i].damping>0;
    std::vector<gpu::btGpuXpbdTet> ordered;ordered.reserve(tetCount);
    for(const auto& color:colors)
    {
        for(int i:color) ordered.push_back(tets[i]);
        s.batches.push_back(int(ordered.size()));
    }
    std::vector<gpu::btGpuXpbdVec> zero(count,{0,0,0});int failure=0;
    std::vector<float> masses(count);for(int i=0;i<count;++i) masses[i]=nodes[i].inverseMass;
    if(!s.copy(s.nodes,nodes,count*sizeof(*nodes))||!s.copy(s.tets,ordered.data(),ordered.size()*sizeof(*tets))||
       !s.copy(s.acceptedNodes,nodes,count*sizeof(*nodes))||
       !s.copy(s.forces,zero.data(),zero.size()*sizeof(zero[0]))||!s.copy(s.accumulated,zero.data(),zero.size()*sizeof(zero[0]))||
       !s.copy(s.failure,&failure,sizeof(failure))||!s.copy(s.inverseMasses,masses.data(),masses.size()*sizeof(float))) { s.clear();return 0; }
    // Eight serial passes, with disjoint node copies across groups of eight colors.
    constexpr int passes=8;
    s.copyLanes=(int(colors.size())+passes-1)/passes;
    std::vector<int> active(size_t(s.copyLanes)*count,0);
    std::vector<gpu::btGpuXpbdTet> work;
    s.fastBatches.push_back(0);
    for(int pass=0;pass<passes;++pass)
    {
        for(int color=pass;color<int(colors.size());color+=passes)
            for(int i:colors[color])
            {
                auto tet=tets[i];int lane=color/passes;
                for(int& node:tet.nodes) { active[size_t(lane)*count+node]=1;node+=lane*count; }
                work.push_back(tet);
            }
        s.fastBatches.push_back(int(work.size()));
    }
    struct Quat { float x,y,z,w; };
    std::vector<Quat> rotations(tetCount,{0,0,0,1});
    if(!s.copy(s.fastTets,work.data(),work.size()*sizeof(work[0]))||
       !s.copy(s.copyActive,active.data(),active.size()*sizeof(int))||
       !s.copy(s.rotations,rotations.data(),rotations.size()*sizeof(Quat))||
       !s.copy(s.acceptedRotations,rotations.data(),rotations.size()*sizeof(Quat))||
       (s.copyLanes && !s.check(cuMemAlloc(&s.copies,size_t(count)*s.copyLanes*sizeof(*nodes))))) { s.clear();return 0; }
    s.restNodes.assign(nodes,nodes+count);s.count=count;return 1;
}
int forces(void* value,int count,const gpu::btGpuXpbdVec* values)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count!=s.count||!values) { s.error="Force count mismatch";return 0; }
    for(int i=0;i<count;++i) if(!finite(values[i])) { s.error="Nonfinite force";return 0; }
    return s.check(cuMemcpyHtoD(s.forces,values,count*sizeof(*values)));
}
int updateNodes(void* value,int count,const gpu::btGpuXpbdNode* nodes)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count!=s.count||count<=0||!nodes) { s.error="Node state count mismatch";return 0; }
    if(s.targetCount) { s.error="Release kinematic targets before replacing node state";return 0; }
    std::vector<float> masses(count);
    for(int i=0;i<count;++i)
    {
        const auto& n=nodes[i];
        if(!finite(n.position)||!finite(n.positionResidual)||!finite(n.velocity)||!finite(n.velocityResidual)||!std::isfinite(n.inverseMass)||n.inverseMass<0||
           !std::isfinite(n.damping)||n.damping<0) { s.error="Invalid node state";return 0; }
        masses[i]=n.inverseMass;
    }
    if(s.contactsReady)
        for(int i=0;i<count;++i)
            if(!sameVector(nodes[i].position,s.contactNodes[i].position)||!sameVector(nodes[i].positionResidual,s.contactNodes[i].positionResidual)||nodes[i].inverseMass!=s.contactNodes[i].inverseMass)
                {s.contactsReady=false;break;}
    // Diagnostics: reuse ignores velocities, so contacts may have been swept with outdated motion.
    if(s.contactsReady&&s.diagnosticsEnabled)
    {
        float worst=0;int worstNode=-1;
        for(int i=0;i<count;++i)
        {
            const float change=diagnosticLength(diagnosticSub(nodes[i].velocity,s.contactNodes[i].velocity));
            if(change>worst) {worst=change;worstNode=i;}
        }
        if(worst*s.speculativeDt>.1f*s.margin)
            s.diagnostics+=diagnosticFormat("GPU_PENETRATION stale reused contacts: node %d velocity changed by %.4g mm/s after the contact query (%.4f mm per substep, margin %.4f mm)\n",
                worstNode,worst,worst*s.speculativeDt,s.margin);
    }
    return s.check(cuMemcpyHtoD(s.nodes,nodes,size_t(count)*sizeof(*nodes))) &&
        s.check(cuMemcpyHtoD(s.inverseMasses,masses.data(),masses.size()*sizeof(float)));
}
bool updateSurface(State& s)
{
    void* args[]={&s.nodes,&s.maps,&s.positions,&s.vertexCount};
    return s.launch(s.skin,s.vertexCount,args);
}
int bodyFilters(void* value,int count,const gpu::btGpuXpbdBodyFilter* filters)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count<0||(count&&!filters)) {s.error="Invalid body filter table";return 0;}
    if(count==s.bodyFilterCount&&(!count||!std::memcmp(filters,s.hostBodyFilters.data(),count*sizeof(*filters)))) return 1;
    CUdeviceptr replacement=0;
    if(count!=s.bodyFilterCount)
    {
        if(!s.copy(replacement,filters,count*sizeof(*filters))) {if(replacement) cuMemFree(replacement);return 0;}
        s.clearGraph();if(s.bodyFilters) cuMemFree(s.bodyFilters);
        s.bodyFilters=replacement;s.bodyFilterCount=count;
    }
    else if(count&&!s.check(cuMemcpyHtoD(s.bodyFilters,filters,count*sizeof(*filters)))) return 0;
    s.contactsReady=false;
    s.hostBodyFilters.clear();if(count) s.hostBodyFilters.assign(filters,filters+count);
    return 1;
}
int disabledPairs(void* value,int count,const gpu::btGpuXpbdDisabledPair* pairs)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count<0 || (count && !pairs)) { s.error="Invalid disabled collision pairs";return 0; }
    std::vector<unsigned long long> keys;keys.reserve(count);
    for(int i=0;i<count;++i)
    {
        int a=pairs[i].bodyA,b=pairs[i].bodyB;
        if(a<0||b<0) { s.error="Invalid collision body ID";return 0; }
        if(a>b) std::swap(a,b);
        keys.push_back((static_cast<unsigned long long>(a)<<32)|static_cast<unsigned int>(b));
    }
    std::sort(keys.begin(),keys.end());keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
    s.contactsReady=false;
    if(keys.size()==size_t(s.disabledPairCount))
        return keys.empty()||s.check(cuMemcpyHtoD(s.disabledPairs,keys.data(),keys.size()*sizeof(keys[0])));
    CUdeviceptr replacement=0;
    if(!s.copy(replacement,keys.data(),keys.size()*sizeof(keys[0])))
    {
        if(replacement) cuMemFree(replacement);
        return 0;
    }
    s.clearGraph();
    if(s.disabledPairs) cuMemFree(s.disabledPairs);
    s.disabledPairs=replacement;s.disabledPairCount=int(keys.size());return 1;
}
int friction(void* value,int count,const float* coefficients)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count<0||(count&&!coefficients)) { s.error="Invalid friction table";return 0; }
    for(int i=0;i<count;++i) if(!std::isfinite(coefficients[i])||coefficients[i]<0)
        { s.error="Friction must be finite and nonnegative";return 0; }
    s.contactsReady=false;
    if(count==s.frictionCount)
        return !count||s.check(cuMemcpyHtoD(s.friction,coefficients,size_t(count)*sizeof(*coefficients)));
    CUdeviceptr replacement=0;
    if(!s.copy(replacement,coefficients,count*sizeof(float)))
    {
        if(replacement) cuMemFree(replacement);return 0;
    }
    s.clearGraph();
    if(s.friction) cuMemFree(s.friction);
    s.friction=replacement;s.frictionCount=count;return 1;
}
int surface(void* value,int vertexCount,const gpu::btGpuXpbdSurfaceVertex* vertices,int triangleCount,
    const gpu::btGpuXpbdSurfaceTriangle* triangles,float margin,float clearance)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(vertexCount<=0||triangleCount<=0||!vertices||!triangles||!std::isfinite(margin)||!std::isfinite(clearance)||margin<=0||clearance<0||clearance>margin)
    { s.error="Invalid collision surface";return 0; }
    std::vector<gpu::btGpuXpbdNode> nodes(s.count);
    if(!s.check(cuMemcpyDtoH(nodes.data(),s.nodes,nodes.size()*sizeof(nodes[0])))) return 0;
    std::vector<gpu::btGpuXpbdRigid> rigidStates(s.rigidCount);
    if(s.rigidCount&&!s.check(cuMemcpyDtoH(rigidStates.data(),s.rigids,rigidStates.size()*sizeof(rigidStates[0])))) return 0;
    std::vector<gpu::btGpuXpbdVec> points(vertexCount),centers(triangleCount);
    for(int i=0;i<vertexCount;++i)
    {
        const auto& v=vertices[i];auto p=v.offset;float sum=0;bool dynamic=false;
        if(!finite(p)||v.body<0) { s.error="Invalid surface vertex";return 0; }
        if(v.nodes[0]<-1)
            for(int j=0;j<4;++j)
                if(v.weights[j]!=0||(j&&v.nodes[j]!=-1)) {s.error="Rigid surface support must contain only a rigid-local point";return 0;}
        for(int j=0;j<4;++j)
        {
            if((v.nodes[j]<-1&&(j!=0||-2-v.nodes[j]>=s.rigidCount))||v.nodes[j]>=s.count||!std::isfinite(v.weights[j])) { s.error="Invalid surface support";return 0; }
            if(v.nodes[j]>=0)
            {
                dynamic=true;sum+=v.weights[j];auto n=nodes[v.nodes[j]].position;
                p.x+=n.x*v.weights[j];p.y+=n.y*v.weights[j];p.z+=n.z*v.weights[j];
            }
        }
        if(dynamic&&std::fabs(sum-1)>1.e-4f) { s.error="Surface weights must sum to one";return 0; }
        if(v.nodes[0]<-1)
        {
            const auto& r=rigidStates[-2-v.nodes[0]];float x=r.orientation[0],y=r.orientation[1],z=r.orientation[2],w=r.orientation[3];
            float tx=2*(y*p.z-z*p.y),ty=2*(z*p.x-x*p.z),tz=2*(x*p.y-y*p.x);
            p={p.x+w*tx+y*tz-z*ty+r.position.x,p.y+w*ty+z*tx-x*tz+r.position.y,p.z+w*tz+x*ty-y*tx+r.position.z};
        }
        points[i]=p;
    }
    std::vector<int> incident(vertexCount,0),vertexTriangles(vertexCount,-1);
    std::map<int,std::pair<int,int>> notificationTriangleRanges;
    for(int i=0;i<triangleCount;++i)
    {
        auto& c=centers[i];c={0,0,0};int body=-1,rigid=-1;
        for(int id:triangles[i].vertices)
        {
            if(id<0||id>=vertexCount) { s.error="Invalid collision triangle index";return 0; }
            incident[id]=1;if(vertexTriangles[id]<0) vertexTriangles[id]=i;
            if(body>=0&&vertices[id].body!=body) { s.error="Triangle spans bodies";return 0; }body=vertices[id].body;
            const int support=vertices[id].nodes[0]<-1?-2-vertices[id].nodes[0]:-1;
            if(id==triangles[i].vertices[0]) rigid=support;
            else if(support!=rigid) {s.error="Triangle spans rigid supports";return 0;}
            c.x+=points[id].x/3;c.y+=points[id].y/3;c.z+=points[id].z/3;
        }
    }
    for(int i=0;i<triangleCount;++i)
    {
        const int body=vertices[triangles[i].vertices[0]].body;
        auto range=notificationTriangleRanges.emplace(body,std::make_pair(i,i+1)).first;
        range->second.second=i+1;
    }
    struct Bvh { int left,right,parent,triangle,body; };
    struct Box { gpu::btGpuXpbdVec low,high; };
    std::vector<Bvh> tree;std::vector<int> leaves,order(triangleCount);std::iota(order.begin(),order.end(),0);
    std::function<int(int,int,int)> build=[&](int begin,int end,int parent)
    {
        int index=int(tree.size());tree.push_back({-1,-1,parent,-1,-1});
        if(end-begin==1)
        {
            tree[index].triangle=order[begin];tree[index].body=vertices[triangles[order[begin]].vertices[0]].body;
            leaves.push_back(index);return index;
        }
        float lo[3]={INFINITY,INFINITY,INFINITY},hi[3]={-INFINITY,-INFINITY,-INFINITY};
        for(int k=begin;k<end;++k) { auto p=centers[order[k]];float v[]={p.x,p.y,p.z};for(int j=0;j<3;++j) {lo[j]=std::min(lo[j],v[j]);hi[j]=std::max(hi[j],v[j]);} }
        int axis=0;for(int j=1;j<3;++j) if(hi[j]-lo[j]>hi[axis]-lo[axis]) axis=j;
        int mid=(begin+end)/2;
        std::nth_element(order.begin()+begin,order.begin()+mid,order.begin()+end,[&](int a,int b)
        { auto x=centers[a],y=centers[b];return axis==0?x.x<y.x:(axis==1?x.y<y.y:x.z<y.z); });
        int left=build(begin,mid,index),right=build(mid,end,index);tree[index].left=left;tree[index].right=right;
        tree[index].body=tree[left].body==tree[right].body?tree[left].body:-1;return index;
    };
    // Keep each body's triangles below one root so pair filters prune before triangle traversal.
    const auto bodyOf=[&](int triangle) {return vertices[triangles[triangle].vertices[0]].body;};
    std::sort(order.begin(),order.end(),[&](int a,int b){return bodyOf(a)<bodyOf(b);});
    std::vector<int> bodyOffsets{0};
    for(int i=1;i<triangleCount;++i) if(bodyOf(order[i])!=bodyOf(order[i-1])) bodyOffsets.push_back(i);
    bodyOffsets.push_back(triangleCount);
    std::function<int(int,int,int)> buildBodies=[&](int begin,int end,int parent)
    {
        if(end-begin==1) return build(bodyOffsets[begin],bodyOffsets[end],parent);
        int index=int(tree.size());tree.push_back({-1,-1,parent,-1,-1});
        int mid=(begin+end)/2;
        int left=buildBodies(begin,mid,index),right=buildBodies(mid,end,index);
        tree[index].left=left;tree[index].right=right;return index;
    };
    buildBodies(0,int(bodyOffsets.size())-1,-1);
    int tetCount=s.batches.back();std::vector<gpu::btGpuXpbdTet> tets(tetCount);
    if(tetCount&&!s.check(cuMemcpyDtoH(tets.data(),s.tets,tets.size()*sizeof(tets[0])))) return 0;
    std::vector<bool> volumeNode(s.count,false);
    for(const auto& tet:tets) for(int n:tet.nodes) volumeNode[n]=true;
    for(int i=0;i<vertexCount;++i) if(!incident[i]&&vertices[i].nodes[0]>=0&&
        vertices[i].nodes[1]<0&&vertices[i].nodes[2]<0&&vertices[i].nodes[3]<0&&vertices[i].weights[0]==1&&
        vertices[i].offset.x==0&&vertices[i].offset.y==0&&vertices[i].offset.z==0&&volumeNode[vertices[i].nodes[0]])
        incident[i]=2; // Material samples use the same face-only contact rule as mesh vertices.
    std::vector<int> parent(s.count),componentBody(s.count,-1),tetBodies(tetCount,-1);std::iota(parent.begin(),parent.end(),0);
    auto root=[&](int n) { while(parent[n]!=n) { parent[n]=parent[parent[n]];n=parent[n]; }return n; };
    for(const auto& t:tets) for(int j=1;j<4;++j) parent[root(t.nodes[j])]=root(t.nodes[0]);
    for(int i=0;i<vertexCount;++i) for(int n:vertices[i].nodes) if(n>=0)
    {
        int component=root(n);
        if(componentBody[component]>=0&&componentBody[component]!=vertices[i].body) { s.error="Simulation component spans collision bodies";return 0; }
        componentBody[component]=vertices[i].body;
    }
    for(int i=0;i<tetCount;++i) tetBodies[i]=componentBody[root(tets[i].nodes[0])];
    std::vector<int> volumeBodies=tetBodies;std::sort(volumeBodies.begin(),volumeBodies.end());
    volumeBodies.erase(std::unique(volumeBodies.begin(),volumeBodies.end()),volumeBodies.end());
    volumeBodies.erase(std::remove(volumeBodies.begin(),volumeBodies.end(),-1),volumeBodies.end());
    // Match PhysX exact-surface cooking: intersect rest AABBs, then include
    // the three vertex embedding tetrahedra, including extrapolated vertices.
    std::vector<Box> tetBounds(tetCount);
    std::map<std::array<int,4>,int> embeddingTets;
    auto extend=[](Box& box,gpu::btGpuXpbdVec p)
    {
        box.low={std::min(box.low.x,p.x),std::min(box.low.y,p.y),std::min(box.low.z,p.z)};
        box.high={std::max(box.high.x,p.x),std::max(box.high.y,p.y),std::max(box.high.z,p.z)};
    };
    for(int i=0;i<tetCount;++i)
    {
        auto p=s.restNodes[tets[i].nodes[0]].position;tetBounds[i]={p,p};
        std::array<int,4> key;
        for(int j=0;j<4;++j) { key[j]=tets[i].nodes[j];extend(tetBounds[i],s.restNodes[key[j]].position); }
        std::sort(key.begin(),key.end());embeddingTets[key]=i;
    }
    std::vector<int> offsets(triangleCount+1,0),candidates;
    for(int i=0;i<triangleCount;++i)
    {
        Box bound={{INFINITY,INFINITY,INFINITY},{-INFINITY,-INFINITY,-INFINITY}};
        bool dynamic=false;std::vector<int> embedded;
        for(int id:triangles[i].vertices)
        {
            const auto& v=vertices[id];auto p=v.offset;std::array<int,4> key;
            for(int j=0;j<4;++j)
            {
                key[j]=v.nodes[j];if(key[j]<0) continue;dynamic=true;
                auto x=s.restNodes[key[j]].position;
                p.x+=x.x*v.weights[j];p.y+=x.y*v.weights[j];p.z+=x.z*v.weights[j];
            }
            extend(bound,p);std::sort(key.begin(),key.end());auto entry=embeddingTets.find(key);
            if(entry!=embeddingTets.end()) embedded.push_back(entry->second);
        }
        if(dynamic)
        {
            int body=vertices[triangles[i].vertices[0]].body;
            for(int j=0;j<tetCount;++j)
            {
                const auto& b=tetBounds[j];
                if(tetBodies[j]==body&&bound.low.x<=b.high.x&&bound.high.x>=b.low.x&&
                    bound.low.y<=b.high.y&&bound.high.y>=b.low.y&&bound.low.z<=b.high.z&&bound.high.z>=b.low.z) candidates.push_back(j);
            }
            for(int j:embedded) if(std::find(candidates.begin()+offsets[i],candidates.end(),j)==candidates.end()) candidates.push_back(j);
        }
        offsets[i+1]=int(candidates.size());
    }
    s.clearSurface();std::vector<Box> boxes(tree.size());std::vector<int> ready(tree.size(),0);
    s.volumeCount=int(volumeBodies.size());
    std::vector<gpu::btGpuXpbdVec> corrections(s.count,{0,0,0});
    if(!s.copy(s.volumeBodies,volumeBodies.data(),volumeBodies.size()*sizeof(int))||
       !s.copy(s.remapOffsets,offsets.data(),offsets.size()*sizeof(int))||!s.copy(s.remapTets,candidates.data(),candidates.size()*sizeof(int))||
       !s.copy(s.tetBodies,tetBodies.data(),tetBodies.size()*sizeof(int))||!s.copy(s.maps,vertices,vertexCount*sizeof(*vertices))||!s.copy(s.positions,points.data(),points.size()*sizeof(points[0]))||
       !s.copy(s.vertexTriangles,vertexTriangles.data(),vertexTriangles.size()*sizeof(int))||!s.copy(s.triangles,triangles,triangleCount*sizeof(*triangles))||!s.copy(s.incident,incident.data(),incident.size()*sizeof(int))||!s.copy(s.tree,tree.data(),tree.size()*sizeof(Bvh))||
       !s.copy(s.leaves,leaves.data(),leaves.size()*sizeof(int))||!s.copy(s.boxes,boxes.data(),boxes.size()*sizeof(Box))||
       !s.copy(s.ready,ready.data(),ready.size()*sizeof(int))||!s.copy(s.corrections,corrections.data(),corrections.size()*sizeof(corrections[0])))
    { s.clearSurface();return 0; }
    if(!s.check(cuMemAlloc(&s.contactCache,s.contactCapacity*176))||!s.check(cuMemAlloc(&s.contactCount,sizeof(int)))||!s.check(cuMemAlloc(&s.references,s.count*sizeof(int)))||
       !s.check(cuMemAlloc(&s.motion,size_t(vertexCount)*sizeof(gpu::btGpuXpbdVec))))
    { s.clearSurface();return 0; }
    s.notificationTriangleRanges=std::move(notificationTriangleRanges);
    s.diagnosticVertexBodies.resize(vertexCount);for(int i=0;i<vertexCount;++i) s.diagnosticVertexBodies[i]=vertices[i].body;
    s.diagnosticTriangles.assign(triangles,triangles+triangleCount);s.diagnosticMaps.assign(vertices,vertices+vertexCount);
    s.vertexCount=vertexCount;s.triangleCount=triangleCount;s.treeCount=int(tree.size());s.margin=margin;s.clearance=clearance;return 1;
}
int surfacePositions(void* value,int count,gpu::btGpuXpbdVec* positions)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count!=s.vertexCount||!positions) { s.error="Surface download count mismatch";return 0; }
    return updateSurface(s)&&s.check(cuMemcpyDtoH(positions,s.positions,count*sizeof(*positions)));
}
int embed(void* value,int count,const gpu::btGpuXpbdVec* points,int begin,int end,int body,gpu::btGpuXpbdSurfaceVertex* maps)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count<=0||!points||!maps||begin<0||end>s.count||begin>=end||body<0||s.batches.empty()) { s.error="Invalid embedding request";return 0; }
    for(int i=0;i<count;++i) if(!finite(points[i])) { s.error="Nonfinite embedding point";return 0; }
    CUdeviceptr input=0,output=0;int failure=0,tetCount=s.batches.back();
    bool ok=s.copy(input,points,count*sizeof(*points))&&s.check(cuMemAlloc(&output,count*sizeof(*maps)))&&
        s.check(cuMemcpyHtoD(s.failure,&failure,sizeof(failure)));
    if(ok)
    {
        for(int start=0;start<count&&ok;start+=8192)
        {
            int batch=std::min(8192,count-start);CUdeviceptr in=input+start*sizeof(*points),out=output+start*sizeof(*maps);
            void* args[]={&s.nodes,&s.tets,&tetCount,&in,&out,&batch,&begin,&end,&body,&s.failure};
            ok=s.launch(s.embed,batch,args)&&s.check(cuCtxSynchronize());
        }
        ok=ok&&s.check(cuMemcpyDtoH(maps,output,count*sizeof(*maps)))&&s.check(cuMemcpyDtoH(&failure,s.failure,sizeof(failure)));
    }
    if(input) cuMemFree(input);if(output) cuMemFree(output);
    if(failure) { s.error="No eligible embedding tetrahedron";return 0; }return ok;
}
int targets(void* value,int count,const gpu::btGpuXpbdTarget* values)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count<0||count>s.count||(count&&!values)) { s.error="Invalid target count";return 0; }
    std::vector<int> ids;std::vector<bool> used(s.count,false);
    for(int i=0;i<count;++i)
    {
        if(values[i].node<0||values[i].node>=s.count||!finite(values[i].position)||used[values[i].node]) { s.error="Invalid kinematic target";return 0; }
        ids.push_back(values[i].node);used[values[i].node]=true;
    }
    if(count||s.targetCount) s.contactsReady=false;
    if(ids!=s.targetIds)
    {
        s.clearGraph();
        void* args[]={&s.nodes,&s.targets,&s.inverseMasses,&s.targetCount};
        if(!s.launch(s.releaseDrive,s.targetCount,args)||!s.check(cuStreamSynchronize(s.stream))) return 0;
        if(s.targets) cuMemFree(s.targets);if(s.driveStart) cuMemFree(s.driveStart);
        s.targets=s.driveStart=0;s.targetCount=0;s.targetIds.clear();
        if(count&&(!s.copy(s.targets,values,count*sizeof(*values))||!s.check(cuMemAlloc(&s.driveStart,count*sizeof(gpu::btGpuXpbdVec))))) return 0;
        s.targetCount=count;s.targetIds=ids;return 1;
    }
    return !count||s.check(cuMemcpyHtoD(s.targets,values,count*sizeof(*values)));
}
int springs(void* value,int count,const gpu::btGpuXpbdSpring* values)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count<0||(count&&!values)) { s.error="Invalid mouse spring array";return 0; }
    for(int i=0;i<count;++i)
    {
        const auto& v=values[i];
        if(v.node<0||v.node>=s.count||!finite(v.target)||!std::isfinite(v.stiffness)||v.stiffness<0||
           !std::isfinite(v.damping)||v.damping<0||!std::isfinite(v.maxForce)||v.maxForce<0)
            { s.error="Invalid mouse spring";return 0; }
    }
    if(count!=s.springCount)
    {
        CUdeviceptr replacement=0;
        if(!s.copy(replacement,values,count*sizeof(*values)))
        {
            if(replacement) cuMemFree(replacement);return 0;
        }
        s.clearGraph();if(s.springs) cuMemFree(s.springs);
        s.springs=replacement;s.springCount=count;return 1;
    }
    return !count||s.check(cuMemcpyHtoD(s.springs,values,count*sizeof(*values)));
}
int setRigids(void* value,int count,const gpu::btGpuXpbdRigid* bodies,bool update)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count<0||(count&&!bodies)) { s.error="Invalid rigid count";return 0; }
    for(int i=0;i<count;++i)
    {
        const auto& r=bodies[i];float q2=0;for(float v:r.orientation) q2+=v*v;
        if(!finite(r.position)||!finite(r.positionResidual)||!finite(r.linearVelocity)||!finite(r.angularVelocity)||!finite(r.force)||!finite(r.torque)||
           !finite(r.inverseInertia)||!std::isfinite(r.inverseMass)||r.inverseMass<0||
           !std::isfinite(q2)||std::fabs(q2-1)>2.e-6f||!std::isfinite(r.linearDamping)||r.linearDamping<0||
           !std::isfinite(r.angularDamping)||r.angularDamping<0||r.inverseInertia.x<0||r.inverseInertia.y<0||r.inverseInertia.z<0||
           (r.inverseMass==0&&(r.inverseInertia.x!=0||r.inverseInertia.y!=0||r.inverseInertia.z!=0))||
           (r.inverseMass>0&&(r.inverseInertia.x<=0||r.inverseInertia.y<=0||r.inverseInertia.z<=0)))
        { s.error="Invalid rigid state or inertia";return 0; }
    }
    if(update)
    {
        if(count!=s.rigidCount) {s.error="Rigid update count mismatch";return 0;}
        if(s.contactsReady)
            for(int i=0;i<count;++i)
            {
                const auto& a=bodies[i];const auto& b=s.contactRigids[i];
                if(!sameVector(a.position,b.position)||!sameVector(a.positionResidual,b.positionResidual)||a.inverseMass!=b.inverseMass||
                   !std::equal(a.orientation,a.orientation+4,b.orientation)) {s.contactsReady=false;break;}
            }
        // Diagnostics: reuse ignores velocities, so contacts may have been swept with outdated motion.
        if(s.contactsReady&&s.diagnosticsEnabled)
            for(int i=0;i<count;++i)
            {
                const auto& a=bodies[i];const auto& b=s.contactRigids[i];
                const float linear=diagnosticLength(diagnosticSub(a.linearVelocity,b.linearVelocity));
                const float angular=diagnosticLength(diagnosticSub(a.angularVelocity,b.angularVelocity));
                if(linear*s.speculativeDt>.1f*s.margin||angular*s.speculativeDt>1.e-3f)
                    s.diagnostics+=diagnosticFormat("GPU_PENETRATION stale reused contacts: rigid %d (inverseMass %.4g) velocity changed by %.4g mm/s, angular by %.4g rad/s after the contact query (%.4f mm, %.5f rad per substep, margin %.4f mm)\n",
                        i,a.inverseMass,linear,angular,linear*s.speculativeDt,angular*s.speculativeDt,s.margin);
            }
        return !count||s.check(cuMemcpyHtoD(s.rigids,bodies,size_t(count)*sizeof(*bodies)));
    }
    CUdeviceptr next=0,accepted=0,start=0,impulse=0,torque=0,references=0;
    if(!s.copy(next,bodies,size_t(count)*sizeof(*bodies))||!s.copy(accepted,bodies,size_t(count)*sizeof(*bodies))||
       (count&&(!s.check(cuMemAlloc(&start,size_t(count)*sizeof(*bodies)))||
       !s.check(cuMemAlloc(&impulse,size_t(count)*sizeof(gpu::btGpuXpbdVec)))||
       !s.check(cuMemAlloc(&torque,size_t(count)*sizeof(gpu::btGpuXpbdVec)))||
       !s.check(cuMemAlloc(&references,size_t(count)*sizeof(int))))))
    {for(auto p:{next,accepted,start,impulse,torque,references}) if(p) cuMemFree(p);return 0;}
    // Replacing body IDs invalidates every surface and attachment referring to them.
    s.clearSurface();for(auto p:{s.rigids,s.acceptedRigids,s.attachments,s.startRigids,s.rigidImpulse,s.rigidTorqueImpulse,s.rigidReferences}) if(p) cuMemFree(p);
    if(s.joints) cuMemFree(s.joints);s.joints=0;s.jointBatches.clear();
    s.startRigids=start;s.rigidImpulse=impulse;s.rigidTorqueImpulse=torque;s.rigidReferences=references;
    s.rigids=next;s.acceptedRigids=accepted;s.rigidCount=count;s.attachments=0;s.attachmentBatches.clear();s.clearAttachmentSchedule();s.clearRigidGroups();
    void* args[]={&s.rigids,&s.startRigids,&s.rigidImpulse,&s.rigidTorqueImpulse,&s.rigidReferences};
    return s.launch(s.bindRigids,1,args)&&s.check(cuStreamSynchronize(s.stream));
}
int rigids(void* value,int count,const gpu::btGpuXpbdRigid* bodies) { return setRigids(value,count,bodies,false); }
int updateRigids(void* value,int count,const gpu::btGpuXpbdRigid* bodies) { return setRigids(value,count,bodies,true); }
int downloadRigids(void* value,int count,gpu::btGpuXpbdRigid* bodies)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count!=s.rigidCount||(count&&!bodies)) { s.error="Rigid download count mismatch";return 0; }
    return !count||s.check(cuMemcpyDtoH(bodies,s.rigids,size_t(count)*sizeof(*bodies)));
}
int attachments(void* value,int count,const gpu::btGpuXpbdAttachment* input)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count<0||(count&&!input)) { s.error="Invalid attachment count";return 0; }
    std::vector<std::vector<int>> entitiesOf(count);
    for(int i=0;i<count;++i)
    {
        const auto& a=input[i];auto& entities=entitiesOf[i];
        if(!std::isfinite(a.compliance)||a.compliance<0) {s.error="Invalid attachment compliance";return 0;}
        for(const auto& e:{a.a,a.b})
        {
            if(e.rigid< -1||e.rigid>=s.rigidCount||!finite(e.point)||!finite(e.pointResidual)) {s.error="Invalid attachment endpoint";return 0;}
            if(e.rigid>=0) entities.push_back(s.count+e.rigid);
            else
            {
                // Signed weights extrapolate an embedded point from a nearby tetrahedron (soft-to-soft links).
                float sum=0,magnitude=0;bool supported=false;
                for(int j=0;j<4;++j)
                {
                    if(e.nodes[j]< -1||e.nodes[j]>=s.count||!std::isfinite(e.weights[j])||std::fabs(e.weights[j])>64||
                       (e.nodes[j]<0&&e.weights[j]!=0)) {s.error="Invalid attachment weights";return 0;}
                    if(e.nodes[j]>=0&&e.weights[j]!=0) {entities.push_back(e.nodes[j]);sum+=e.weights[j];magnitude+=std::fabs(e.weights[j]);supported=true;}
                }
                if(supported&&std::fabs(sum-1)>2.e-6f*std::max(1.f,magnitude)) {s.error="Attachment weights must sum to one";return 0;}
            }
        }
        std::sort(entities.begin(),entities.end());
        if(std::adjacent_find(entities.begin(),entities.end())!=entities.end()) {s.error="Attachment endpoints share a degree of freedom";return 0;}
    }
    s.diagnosticAttachedTo.assign(s.count,-1);
    for(int i=0;i<count;++i)
        for(auto [node,other]:{std::pair{input[i].a,input[i].b},std::pair{input[i].b,input[i].a}})
            if(node.rigid<0) for(int j=0;j<4;++j) if(node.nodes[j]>=0&&node.weights[j]!=0) s.diagnosticAttachedTo[node.nodes[j]]=other.rigid>=0?other.rigid:-2;
    // Anchors on one rigid conflict pairwise, so coloring serializes them; solve them as one block per rigid instead.
    constexpr size_t rigidGroupMinimum=16;
    const auto nodePoint=[](const gpu::btGpuXpbdEndpoint& e)
    {
        if(e.rigid>=0) return false;
        for(int j=0;j<4;++j) if(e.nodes[j]>=0&&e.weights[j]!=0) return true;
        return false;
    };
    std::map<int,std::vector<int>> rigidAnchors;
    for(int i=0;i<count;++i)
    {
        const auto& a=input[i];
        if(a.b.rigid>=0&&nodePoint(a.a)) rigidAnchors[a.b.rigid].push_back(i);
        else if(a.a.rigid>=0&&nodePoint(a.b)) rigidAnchors[a.a.rigid].push_back(i);
    }
    std::vector<char> grouped(count,0),nodeUsed(size_t(s.count),0);
    std::vector<gpu::btGpuXpbdAttachment> groupAnchors;std::vector<std::array<int,4>> groups;
    for(const auto& [rigid,list]:rigidAnchors)
    {
        if(list.size()<rigidGroupMinimum) continue;
        const int begin=int(groupAnchors.size());
        for(int i:list)
        {
            // The block solve corrects every grouped node once; a node shared with another grouped anchor stays in the colored sweep.
            bool shared=false;for(int entity:entitiesOf[i]) if(entity<s.count&&nodeUsed[entity]) shared=true;
            if(shared) continue;
            for(int entity:entitiesOf[i]) if(entity<s.count) nodeUsed[entity]=1;
            auto anchor=input[i];if(anchor.a.rigid>=0) std::swap(anchor.a,anchor.b); // The kernel expects the rigid as endpoint b.
            groupAnchors.push_back(anchor);grouped[i]=1;
        }
        if(int(groupAnchors.size())>begin) groups.push_back({begin,int(groupAnchors.size())-begin,rigid,0});
    }
    std::vector<std::vector<int>> colors,entityColors(size_t(s.count)+s.rigidCount);
    for(int i=0;i<count;++i)
    {
        if(grouped[i]) continue;
        const auto& entities=entitiesOf[i];
        std::vector<bool> used(colors.size(),false);for(int entity:entities) for(int c:entityColors[entity]) used[c]=true;
        int c=0;while(c<int(used.size())&&used[c]) ++c;if(c==int(colors.size())) colors.emplace_back();
        colors[c].push_back(i);for(int entity:entities) entityColors[entity].push_back(c);
    }
    std::vector<gpu::btGpuXpbdAttachment> ordered;std::vector<int> batches{0};
    for(const auto& color:colors) {for(int i:color) ordered.push_back(input[i]);batches.push_back(int(ordered.size()));}
    // Captured kernels retain pointers and batch bounds; values can change in place.
    if(batches==s.attachmentBatches&&groups==s.rigidGroupsHost)
        return (ordered.empty()||s.check(cuMemcpyHtoD(s.attachments,ordered.data(),ordered.size()*sizeof(ordered[0]))))&&
            (groupAnchors.empty()||s.check(cuMemcpyHtoD(s.rigidGroupAnchors,groupAnchors.data(),groupAnchors.size()*sizeof(groupAnchors[0]))));
    CUdeviceptr next=0;if(!s.copy(next,ordered.data(),ordered.size()*sizeof(ordered[0]))) {if(next) cuMemFree(next);return 0;}
    CUdeviceptr nextGroupAnchors=0,nextGroups=0;
    if(!s.copy(nextGroupAnchors,groupAnchors.data(),groupAnchors.size()*sizeof(groupAnchors[0]))||
       !s.copy(nextGroups,groups.data(),groups.size()*sizeof(groups[0])))
        {for(auto p:{next,nextGroupAnchors,nextGroups}) if(p) cuMemFree(p);return 0;}
    // Large colors keep a full-grid launch; one 256-thread block covers anything smaller in a few passes.
    constexpr int packedColorLimit=1024;
    std::vector<int> schedule;std::vector<State::AttachmentRun> runs;size_t forwardRuns=0;
    auto add=[&](int c)
    {
        const int begin=batches[c-1],count=batches[c]-begin,index=int(schedule.size()/2);
        schedule.push_back(begin);schedule.push_back(count);
        const bool packed=count<=packedColorLimit;
        if(packed&&runs.size()>forwardRuns&&runs.back().packed&&runs.back().end==index) ++runs.back().end;
        else runs.push_back({index,index+1,packed});
    };
    for(size_t c=1;c<batches.size();++c) add(int(c));
    // The rigid block solve runs between the sweeps, so the backward sweep starts a new run.
    forwardRuns=runs.size();
    // A symmetric sweep avoids amplifying residuals between anchors sharing a rigid body.
    for(int c=int(batches.size())-2;c>0;--c) add(c);
    CUdeviceptr scheduleBuffer=0;
    if(!schedule.empty()&&!s.copy(scheduleBuffer,schedule.data(),schedule.size()*sizeof(int)))
        {for(auto p:{next,nextGroupAnchors,nextGroups}) if(p) cuMemFree(p);return 0;}
    s.clearGraph();if(s.attachments) cuMemFree(s.attachments);s.attachments=next;s.attachmentBatches=std::move(batches);
    s.clearAttachmentSchedule();s.attachmentSchedule=scheduleBuffer;s.attachmentScheduleHost=std::move(schedule);s.attachmentRuns=std::move(runs);
    s.attachmentForwardRuns=forwardRuns;
    s.clearRigidGroups();s.rigidGroupAnchors=nextGroupAnchors;s.rigidGroups=nextGroups;s.rigidGroupsHost=std::move(groups);
    return 1;
}
int selfCollision(void* value,int count,const int* bodies)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count<0||(count&&!bodies)) {s.error="Invalid self-collision body count";return 0;}
    std::vector<int> sorted;if(count) sorted.assign(bodies,bodies+count);
    for(int b:sorted) if(b<0) {s.error="Invalid self-collision body ID";return 0;}
    std::sort(sorted.begin(),sorted.end());sorted.erase(std::unique(sorted.begin(),sorted.end()),sorted.end());
    s.contactsReady=false;
    if(sorted.size()==size_t(s.selfBodyCount))
        return sorted.empty()||s.check(cuMemcpyHtoD(s.selfBodies,sorted.data(),sorted.size()*sizeof(sorted[0])));
    CUdeviceptr next=0;if(!s.copy(next,sorted.data(),sorted.size()*sizeof(int))) {if(next) cuMemFree(next);return 0;}
    s.clearGraph();if(s.selfBodies) cuMemFree(s.selfBodies);s.selfBodies=next;s.selfBodyCount=int(sorted.size());return 1;
}
int joints(void* value,int count,const gpu::btGpuXpbdJoint* input)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count<0||(count&&!input)) {s.error="Invalid joint count";return 0;}
    std::vector<std::vector<int>> colors,entityColors(s.rigidCount);
    for(int i=0;i<count;++i)
    {
        const auto& j=input[i];
        if(j.rotationOrder<0||j.rotationOrder>5||(j.bodies[0]>=0&&j.bodies[0]==j.bodies[1])) {s.error="Invalid joint bodies or rotation order";return 0;}
        for(int side=0;side<2;++side)
        {
            float norm=0;for(float q:j.orientations[side]) norm+=q*q;
            if(j.bodies[side]<-1||j.bodies[side]>=s.rigidCount||!finite(j.points[side])||!std::isfinite(norm)||std::fabs(norm-1)>2.e-6f)
            {s.error="Invalid joint frame";return 0;}
        }
        for(const auto& a:j.axes)
        {
            for(float v:{a.lower,a.upper,a.stiffness,a.damping,a.equilibrium,a.velocity,a.maxForce,a.servoTarget,a.bounce,a.stopERP,a.stopCFM,a.motorERP,a.motorCFM})
                if(!std::isfinite(v)) {s.error="Nonfinite joint parameter";return 0;}
            if(a.stiffness<0||a.damping<0||a.maxForce<0||a.bounce<0||a.bounce>1||a.stopERP<0||a.stopERP>1||a.motorERP<0||a.motorERP>1||a.stopCFM<0||a.motorCFM<0||(a.flags&~31))
            {s.error="Invalid joint parameter range";return 0;}
        }
        std::vector<bool> used(colors.size(),false);
        for(int body:j.bodies) if(body>=0) for(int c:entityColors[body]) used[c]=true;
        int color=0;while(color<int(used.size())&&used[color]) ++color;if(color==int(colors.size())) colors.emplace_back();
        colors[color].push_back(i);for(int body:j.bodies) if(body>=0) entityColors[body].push_back(color);
    }
    std::vector<gpu::btGpuXpbdJoint> ordered;std::vector<int> batches{0};
    for(const auto& color:colors){for(int i:color) ordered.push_back(input[i]);batches.push_back(int(ordered.size()));}
    // Moving a mouse joint changes its frame, not the captured solver schedule.
    if(batches==s.jointBatches)
        return ordered.empty()||s.check(cuMemcpyHtoD(s.joints,ordered.data(),ordered.size()*sizeof(ordered[0])));
    CUdeviceptr next=0;if(!s.copy(next,ordered.data(),ordered.size()*sizeof(ordered[0]))) {if(next) cuMemFree(next);return 0;}
    s.clearGraph();if(s.joints) cuMemFree(s.joints);s.joints=next;s.jointBatches=std::move(batches);return 1;
}
bool resetRigidCorrections(State& s)
{
    return !s.rigidCount || (s.check(cuMemsetD32Async(s.rigidImpulse,0,s.rigidCount*sizeof(gpu::btGpuXpbdVec)/sizeof(unsigned),s.stream))&&
        s.check(cuMemsetD32Async(s.rigidTorqueImpulse,0,s.rigidCount*sizeof(gpu::btGpuXpbdVec)/sizeof(unsigned),s.stream))&&
        s.check(cuMemsetD32Async(s.rigidReferences,0,s.rigidCount,s.stream)));
}
bool discoverSurfaceContacts(State& s)
{
    if(!s.vertexCount) return true;
            if(!updateSurface(s)||!s.check(cuMemsetD32Async(s.ready,0,s.treeCount,s.stream))||!s.check(cuMemsetD32Async(s.contactCount,0,1,s.stream))) return 0;
            void* speculateArgs[]={&s.nodes,&s.maps,&s.motion,&s.vertexCount,&s.speculativeDt,&s.speculativeGravity};
            if(!s.launch(s.speculate,s.vertexCount,speculateArgs)) return 0;
            void* refitArgs[]={&s.positions,&s.triangles,&s.tree,&s.leaves,&s.boxes,&s.ready,&s.triangleCount,&s.motion};
            if(!s.launch(s.refit,s.triangleCount,refitArgs)) return 0;
            void* contactArgs[]={&s.nodes,&s.maps,&s.positions,&s.triangles,&s.tree,&s.boxes,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.vertexCount,&s.margin,&s.failure,&s.incident,&s.disabledPairs,&s.disabledPairCount,&s.selfBodies,&s.selfBodyCount,&s.bodyFilters,&s.bodyFilterCount,&s.motion};
            if(!s.launch(s.discoverContacts,s.vertexCount,contactArgs)) return 0;
            void* triangleArgs[]={&s.nodes,&s.maps,&s.positions,&s.triangles,&s.tree,&s.boxes,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.triangleCount,&s.margin,&s.failure,&s.disabledPairs,&s.disabledPairCount,&s.selfBodies,&s.selfBodyCount,&s.bodyFilters,&s.bodyFilterCount,&s.motion};
            if(!s.launch(s.discoverTriangleContacts,s.triangleCount,triangleArgs)) return 0;
            void* volumeArgs[]={&s.maps,&s.positions,&s.triangles,&s.tree,&s.boxes,&s.incident,&s.volumeBodies,&s.volumeCount,&s.vertexCount,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.margin,&s.failure,&s.disabledPairs,&s.disabledPairCount,&s.selfBodies,&s.selfBodyCount,&s.bodyFilters,&s.bodyFilterCount};
            if(!s.launch(s.discoverVolumeContacts,s.vertexCount*s.volumeCount,volumeArgs)) return 0;
            void* refineArgs[]={&s.nodes,&s.maps,&s.positions,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.margin,&s.failure,&s.motion};
            if(!s.check(cuLaunchKernel(s.refineTriangleContacts,1024,1,1,32,4,1,0,s.stream,refineArgs,nullptr))) return 0;
            void* completeArgs[]={&s.positions,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.margin,&s.failure,&s.motion};
            if(!s.launch(s.completeTriangleContacts,16384,completeArgs)) return 0;
            int tetCount=s.batches.back();
            void* prepArgs[]={&s.nodes,&s.tets,&s.tetBodies,&tetCount,&s.remapOffsets,&s.remapTets,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.friction,&s.frictionCount};
            if(!s.launch(s.prepareContacts,16384,prepArgs)) return 0;
    return true;
}
// ---- Temporary penetration diagnostics ----
// Penetrations shallower than this (backend length unit, mm) are ignored.
constexpr float diagnosticTolerance=.05f;
// The end-of-step query searches this far (mm), so penetrations deeper than the solver margin are found too.
float diagnosticSearchMargin(const State& s)
{
    float margin=10.f;
    if(const char* value=std::getenv("BT_GPU_XPBD_DIAG_MARGIN_MM"))
    {
        char* end=nullptr;const float parsed=std::strtof(value,&end);
        if(end!=value&&std::isfinite(parsed)&&parsed>0) margin=parsed;
    }
    return std::max(margin,s.margin);
}
struct DiagnosticFeature
{
    bool valid=false;int bodyA=-1,bodyB=-1;unsigned long long key=0,sourceKey=0;
    std::array<int,3> source{{-1,-1,-1}},target{{-1,-1,-1}};
    gpu::btGpuXpbdVec pointA{},pointB{};
};
// A cached contact's witness points at the given surface positions, as reportContacts measures them.
DiagnosticFeature diagnosticFeature(const State& s,const DiagnosticContact& c,const std::vector<gpu::btGpuXpbdVec>& positions)
{
    DiagnosticFeature f;
    const int vertices=int(s.diagnosticVertexBodies.size()),triangles=int(s.diagnosticTriangles.size());
    if(c.triangle<0||c.triangle>=triangles||int(positions.size())!=vertices) return f;
    auto weighted=[&](const gpu::btGpuXpbdSurfaceTriangle& t,gpu::btGpuXpbdVec w)
    {
        const auto &a=positions[t.vertices[0]],&b=positions[t.vertices[1]],&d=positions[t.vertices[2]];
        return gpu::btGpuXpbdVec{a.x*w.x+b.x*w.y+d.x*w.z,a.y*w.x+b.y*w.y+d.y*w.z,a.z*w.x+b.z*w.y+d.z*w.z};
    };
    const auto& tb=s.diagnosticTriangles[c.triangle];
    for(int j=0;j<3;++j) f.target[j]=tb.vertices[j];
    f.pointB=weighted(tb,c.bary);f.bodyB=s.diagnosticVertexBodies[tb.vertices[0]];
    if(c.triangleA>=0)
    {
        if(c.triangleA>=triangles) return f;
        const auto& ta=s.diagnosticTriangles[c.triangleA];
        for(int j=0;j<3;++j) f.source[j]=ta.vertices[j];
        f.pointA=weighted(ta,c.baryA);f.bodyA=s.diagnosticVertexBodies[ta.vertices[0]];
        f.sourceKey=(1ull<<63)|static_cast<unsigned int>(c.triangleA);
    }
    else
    {
        if(c.vertex<0||c.vertex>=vertices) return f;
        f.source[0]=c.vertex;f.pointA=positions[c.vertex];f.bodyA=s.diagnosticVertexBodies[c.vertex];
        f.sourceKey=static_cast<unsigned int>(c.vertex);
    }
    f.key=f.sourceKey^(static_cast<unsigned long long>(static_cast<unsigned int>(c.triangle))<<31);
    f.valid=std::isfinite(diagnosticDot(f.pointA,f.pointA))&&std::isfinite(diagnosticDot(f.pointB,f.pointB))&&
        std::isfinite(diagnosticDot(c.normal,c.normal))&&diagnosticDot(c.normal,c.normal)>.5f;
    return f;
}
float diagnosticGap(const DiagnosticFeature& f,const DiagnosticContact& c) { return diagnosticDot(diagnosticSub(f.pointA,f.pointB),c.normal); }
template<class Value> float diagnosticFeatureMax(const std::array<int,3>& ids,Value value)
{
    float result=0;for(int id:ids) if(id>=0) result=std::max(result,value(id));return result;
}
bool diagnosticDownloadContacts(State& s,std::vector<DiagnosticContact>& contacts,int& reported)
{
    reported=0;
    if(!s.check(cuStreamSynchronize(s.stream))||!s.check(cuMemcpyDtoH(&reported,s.contactCount,sizeof(int)))) return false;
    contacts.resize(size_t(std::clamp(reported,0,s.contactCapacity)));
    return contacts.empty()||s.check(cuMemcpyDtoH(contacts.data(),s.contactCache,contacts.size()*sizeof(DiagnosticContact)));
}
bool diagnosticDownloadPositions(State& s,CUdeviceptr source,std::vector<gpu::btGpuXpbdVec>& out)
{
    out.resize(size_t(s.vertexCount));
    return s.check(cuStreamSynchronize(s.stream))&&s.check(cuMemcpyDtoH(out.data(),source,out.size()*sizeof(gpu::btGpuXpbdVec)));
}
bool diagnosticInRange(const State& s,const DiagnosticContact& c)
{
    const int vertices=int(s.diagnosticMaps.size()),triangles=int(s.diagnosticTriangles.size());
    return c.triangle>=0&&c.triangle<triangles&&c.triangleA<triangles&&(c.triangleA>=0||(c.vertex>=0&&c.vertex<vertices));
}
// Host copy of the kernels' contactSupport: soft nodes with signed weights; rigid ends have none.
std::vector<std::pair<int,float>> diagnosticSupport(const State& s,const DiagnosticContact& c)
{
    std::vector<std::pair<int,float>> support;
    auto add=[&](const gpu::btGpuXpbdSurfaceVertex& m,float factor)
    {
        for(int k=0;k<4;++k)
        {
            const int id=m.nodes[k];if(id<0) continue;
            auto it=std::find_if(support.begin(),support.end(),[&](const auto& e){return e.first==id;});
            if(it==support.end()) support.push_back({id,m.weights[k]*factor});else it->second+=m.weights[k]*factor;
        }
    };
    if(c.prepared==1) {add(c.simA,1);add(c.simB,-1);return support;}
    if(!diagnosticInRange(s,c)||s.diagnosticMaps.size()!=size_t(s.vertexCount)) return support;
    auto vertex=[&](int v,float factor){if(v>=0&&v<s.vertexCount) add(s.diagnosticMaps[v],factor);};
    if(c.triangleA>=0)
    {
        const auto& a=s.diagnosticTriangles[c.triangleA];
        vertex(a.vertices[0],c.baryA.x);vertex(a.vertices[1],c.baryA.y);vertex(a.vertices[2],c.baryA.z);
    }
    else vertex(c.vertex,1);
    const auto& b=s.diagnosticTriangles[c.triangle];
    vertex(b.vertices[0],-c.bary.x);vertex(b.vertices[1],-c.bary.y);vertex(b.vertices[2],-c.bary.z);
    return support;
}
std::string diagnosticContactName(const DiagnosticContact& c)
{
    return diagnosticFormat("%s %d/tri %d",c.triangleA>=0?"tri":"vertex",c.triangleA>=0?c.triangleA:c.vertex,c.triangle);
}
// For one unresolved contact: contacts sharing its nodes and their normals, attachments on its nodes,
// and how forces, material and contacts changed its separation in the last increment.
void diagnoseConflicts(State& s,const std::vector<DiagnosticContact>& solved,const std::vector<float>& solverGaps,int index,
    const std::vector<gpu::btGpuXpbdVec>& snapshots)
{
    if(index<0||size_t(index)>=solved.size()) return;
    const auto& c=solved[index];const auto support=diagnosticSupport(s,c);
    if(support.empty()) return;
    std::unordered_map<int,float> weightOf;for(auto [node,weight]:support) weightOf[node]=weight;
    int attached=0;std::set<int> attachedTo;
    for(auto [node,weight]:support)
        if(node<int(s.diagnosticAttachedTo.size())&&s.diagnosticAttachedTo[node]!=-1) {++attached;attachedTo.insert(s.diagnosticAttachedTo[node]);}
    std::string partners;for(int r:attachedTo) partners+=r>=0?diagnosticFormat(" r%d",r):std::string(" soft");
    // Each stage's change of this contact's separation: the normal component of the weighted node displacement.
    const int count=s.count;
    auto stageChange=[&](int stage,int node){return diagnosticDot(c.normal,diagnosticSub(snapshots[size_t(stage+1)*count+node],snapshots[size_t(stage)*count+node]));};
    float change[3]={0,0,0};
    if(snapshots.size()==size_t(State::diagnosticSnapshotStages)*count)
        for(auto [node,weight]:support) if(node<count) for(int stage=0;stage<3;++stage) change[stage]+=weight*stageChange(stage,node);
    struct Sharing { float angle,shared;size_t index; };
    std::vector<Sharing> sharing;int opposing=0,oblique=0;
    for(size_t i=0;i<solved.size();++i)
    {
        const auto& o=solved[i];if(i==size_t(index)||(o.state&4)||(o.prepared!=1&&!diagnosticInRange(s,o))) continue;
        float shared=0;for(auto [node,weight]:diagnosticSupport(s,o)) if(auto it=weightOf.find(node);it!=weightOf.end()) shared+=std::fabs(weight*it->second);
        if(shared<=0) continue;
        const float cosine=std::clamp(diagnosticDot(c.normal,o.normal)/std::max(1.e-20f,diagnosticLength(c.normal)*diagnosticLength(o.normal)),-1.f,1.f);
        const float angle=std::acos(cosine)*57.29578f;
        opposing+=angle>90;oblique+=angle>45&&angle<=90;sharing.push_back({angle,shared,i});
    }
    s.diagnostics+=diagnosticFormat("  CONFLICT %s: support nodes %zu (attached %d to%s), contacts sharing nodes %zu (normal angle >90deg %d, 45-90deg %d); "
        "last increment change of its separation: forces %.4f material %.4f contacts %.4f\n",
        diagnosticContactName(c).c_str(),support.size(),attached,partners.empty()?" none":partners.c_str(),sharing.size(),opposing,oblique,change[0],change[1],change[2]);
    std::sort(sharing.begin(),sharing.end(),[](const auto& a,const auto& b){return a.angle>b.angle;});
    for(size_t i=0;i<sharing.size()&&i<5;++i)
    {
        const auto& o=solved[sharing[i].index];
        s.diagnostics+=diagnosticFormat("    SHARES %s angle=%.1f sharedWeight=%.3f solverGap=%.4f impulse=%.6g prepared=%d\n",
            diagnosticContactName(o).c_str(),sharing[i].angle,sharing[i].shared,solverGaps[sharing[i].index],o.impulse,o.prepared);
    }
    if(snapshots.size()!=size_t(State::diagnosticSnapshotStages)*count) return;
    // The support nodes whose material displacement reduced this contact's separation most.
    std::vector<std::pair<float,int>> pushes;
    for(auto [node,weight]:support) if(node<count) pushes.push_back({weight*stageChange(1,node),node});
    std::sort(pushes.begin(),pushes.end());
    for(size_t i=0;i<pushes.size()&&i<3;++i)
    {
        const int node=pushes[i].second;const float weight=weightOf[node];
        const int to=node<int(s.diagnosticAttachedTo.size())?s.diagnosticAttachedTo[node]:-1;
        s.diagnostics+=diagnosticFormat("    NODE %d weight=%.3f separation change: forces %.4f material %.4f contacts %.4f attached=%s\n",node,weight,
            weight*stageChange(0,node),weight*stageChange(1,node),weight*stageChange(2,node),to==-1?"no":to==-2?"soft":diagnosticFormat("r%d",to).c_str());
    }
}
struct DiagnosticPenetration { float gap;int bodyA,bodyB;std::string text;int contact=-1; };
// Classifies each penetration at the end of a step: "unresolved" when its contact was in the solved set,
// "missed" when no contact covered it, with the motion speculation predicted versus the motion that happened.
void diagnoseStep(State& s,const gpu::btGpuXpbdStep& config)
{
    if(!s.vertexCount||int(s.diagnosticVertexBodies.size())!=s.vertexCount||int(s.diagnosticStartPositions.size())!=s.vertexCount) return;
    std::vector<DiagnosticContact> solved,found;int solvedReported=0,foundReported=0;
    std::vector<gpu::btGpuXpbdVec> motion,end;
    // The cache still holds the last substep's contacts with their accumulated impulses.
    if(!diagnosticDownloadContacts(s,solved,solvedReported)||!diagnosticDownloadPositions(s,s.motion,motion)) return;
    if(!updateSurface(s)||!diagnosticDownloadPositions(s,s.positions,end)) return;
    // The separation each solved contact has in the contact solve itself, before rediscovery overwrites the cache.
    std::vector<float> solverGaps(solved.size(),std::numeric_limits<float>::quiet_NaN());
    if(!solved.empty())
    {
        CUdeviceptr output=0;int count=int(solved.size());
        if(s.check(cuMemAlloc(&output,solverGaps.size()*sizeof(float))))
        {
            void* args[]={&s.nodes,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&count,&s.count,&s.rigidCount,&s.vertexCount,&s.triangleCount,&output};
            if(s.launch(s.diagnoseSeparations,count,args)&&s.check(cuStreamSynchronize(s.stream)))
                s.check(cuMemcpyDtoH(solverGaps.data(),output,solverGaps.size()*sizeof(float)));
            cuMemFree(output);
        }
    }
    const auto& start=s.diagnosticStartPositions;
    auto predicted=[&](int v){return diagnosticLength(motion[v]);};
    auto actual=[&](int v){return diagnosticLength(diagnosticSub(end[v],start[v]));};
    std::unordered_set<unsigned long long> solvedKeys;std::set<std::pair<int,int>> solvedPairs;
    std::set<std::pair<unsigned long long,int>> solvedSourceTargets;
    int invalid=0,discarded=0,openAtStart=0,penetratingAtStart=0,solverSatisfied=0,preexistingMissed=0;
    float maxPredicted=0;for(int v=0;v<s.vertexCount;++v) maxPredicted=std::max(maxPredicted,predicted(v));
    std::vector<DiagnosticPenetration> unresolved,missed;
    for(size_t index=0;index<solved.size();++index)
    {
        const auto& c=solved[index];const float solverGap=solverGaps[index];
        // Out-of-range or nonfinite entries would be uninitialized contacts written by a kernel.
        const auto f=diagnosticFeature(s,c,end);
        if(!f.valid) {++invalid;continue;}
        solvedKeys.insert(f.key);solvedPairs.insert(std::minmax(f.bodyA,f.bodyB));solvedSourceTargets.insert({f.sourceKey,f.bodyB});
        if(c.state&4) {++discarded;continue;}
        const float startGap=diagnosticGap(diagnosticFeature(s,c,start),c),gap=diagnosticGap(f,c);
        if(startGap>=0) ++openAtStart;else if(startGap<-diagnosticTolerance) ++penetratingAtStart;
        if(gap>=-diagnosticTolerance) continue;
        // A solver gap at or above the clearance means the solve considers this contact satisfied.
        if(solverGap-s.clearance>=0) ++solverSatisfied;
        unresolved.push_back({gap,f.bodyA,f.bodyB,diagnosticFormat(
            "bodies %d-%d %s %d/tri %d startGap=%.4f endGap=%.4f solverGap=%.4f impulse=%.6g prepared=%d state=%d friction=%.3g predictedSource=%.4f actualSource=%.4f predictedTarget=%.4f actualTarget=%.4f",
            f.bodyA,f.bodyB,c.triangleA>=0?"tri":"vertex",c.triangleA>=0?c.triangleA:c.vertex,c.triangle,startGap,gap,solverGap,c.impulse,c.prepared,c.state,c.friction,
            diagnosticFeatureMax(f.source,predicted),diagnosticFeatureMax(f.source,actual),diagnosticFeatureMax(f.target,predicted),diagnosticFeatureMax(f.target,actual)),int(index)});
    }
    // Rediscover at the final pose without sweeping, over a wider margin; the next step rediscovers anyway.
    const float margin=s.margin,speculativeDt=s.speculativeDt,searchMargin=diagnosticSearchMargin(s);
    s.margin=searchMargin;s.speculativeDt=0;
    const bool queried=discoverSurfaceContacts(s)&&diagnosticDownloadContacts(s,found,foundReported);
    s.margin=margin;s.speculativeDt=speculativeDt;
    int queryFailure=0;
    if(queried) s.check(cuMemcpyDtoH(&queryFailure,s.failure,sizeof(int)));
    s.check(cuMemsetD32Async(s.failure,0,1,s.stream));s.check(cuStreamSynchronize(s.stream));
    std::set<std::pair<int,int>> pairsWithoutContacts;
    for(const auto& c:found)
    {
        if(c.state&4) continue;
        const auto f=diagnosticFeature(s,c,end);if(!f.valid) continue;
        const float gap=diagnosticGap(f,c);
        if(gap>=-diagnosticTolerance||solvedKeys.count(f.key)) continue;
        // Only a feature outside at the step start entered during the step; deeper ones are usually
        // vertices lying behind a face within the search margin, not passing through it.
        const float startGap=diagnosticGap(diagnosticFeature(s,c,start),c);
        if(!(startGap>=-diagnosticTolerance)) {++preexistingMissed;continue;}
        const auto pair=std::minmax(f.bodyA,f.bodyB);
        const char* coverage=!solvedPairs.count(pair)?"pairHadNoContacts":solvedSourceTargets.count({f.sourceKey,f.bodyB})?"sourceHadOtherContactOnBody":"pairHadOtherContacts";
        if(!solvedPairs.count(pair)) pairsWithoutContacts.insert(pair);
        const float sourcePredicted=diagnosticFeatureMax(f.source,predicted),targetPredicted=diagnosticFeatureMax(f.target,predicted);
        missed.push_back({gap,f.bodyA,f.bodyB,diagnosticFormat(
            "bodies %d-%d %s %s %d/tri %d startGap=%.4f endGap=%.4f reach=%.4f predictedSource=%.4f actualSource=%.4f predictedTarget=%.4f actualTarget=%.4f",
            f.bodyA,f.bodyB,coverage,c.triangleA>=0?"tri":"vertex",c.triangleA>=0?c.triangleA:c.vertex,c.triangle,startGap,gap,
            margin+sourcePredicted+targetPredicted,sourcePredicted,diagnosticFeatureMax(f.source,actual),targetPredicted,diagnosticFeatureMax(f.target,actual))});
    }
    const bool notable=!unresolved.empty()||!missed.empty()||invalid||queryFailure||!queried;
    if(!notable&&s.diagnosticStep%120) return;
    s.diagnostics+=diagnosticFormat(
        "GPU_PENETRATION step=%lld (lengths in mm) reused=%d dt=%.6g substeps=%d iterations=%d contactPasses=%d contactRelaxation=%.3g margin=%.4f clearance=%.4f speculativeDt=%.6g speculativeGravity=(%.4g %.4g %.4g) maxPredictedMotion=%.4f targets=%d springs=%d "
        "solvedContacts=%d (capacity %d) invalid=%d discarded=%d openAtStart=%d penetratingAtStart=%d endQuery=%s contacts=%d searchMargin=%.2f failure=%d unresolved=%zu (solver considers %d satisfied) "
        "missed=%zu (plus %d already behind a face at the start) pairsWithoutContacts=%zu\n",
        s.diagnosticStep,int(s.diagnosticReused),config.dt,config.substeps,config.iterations,s.contactPasses,s.contactRelaxation,margin,s.clearance,speculativeDt,s.speculativeGravity.x,s.speculativeGravity.y,s.speculativeGravity.z,maxPredicted,
        s.targetCount,s.springCount,solvedReported,s.contactCapacity,invalid,discarded,openAtStart,penetratingAtStart,queried?"ok":"failed",foundReported,searchMargin,queryFailure,
        unresolved.size(),solverSatisfied,missed.size(),preexistingMissed,pairsWithoutContacts.size());
    // Per iteration, the deepest contact separation and penetrating-contact count after each solve stage.
    const int increments=std::min(config.substeps*config.iterations,int(State::diagnosticTraceIncrements));
    std::vector<float> trace(size_t(3)*State::diagnosticTraceIncrements*State::diagnosticTraceStages);
    if(s.diagnosticTrace&&s.check(cuMemcpyDtoH(trace.data(),s.diagnosticTrace,trace.size()*sizeof(float))))
    {
        static const char* stages[]={"forces","material","contacts","attachments","joints"};
        for(int k=0;k<increments;++k)
        {
            std::string line=diagnosticFormat("  TRACE substep %d iteration %d:",k/config.iterations,k%config.iterations);
            for(int stage=0;stage<State::diagnosticTraceStages;++stage)
            {
                const float* t=&trace[3*(size_t(k)*State::diagnosticTraceStages+stage)];
                line+=t[2]>0?diagnosticFormat(" %s min=%.4f n=%d sum=%.3f;",stages[stage],t[1],int(t[2]),t[0]):diagnosticFormat(" %s none;",stages[stage]);
            }
            s.diagnostics+=line+"\n";
        }
    }
    // Per body pair: how many penetrating features of each kind and the deepest one.
    std::map<std::pair<int,int>,std::array<float,4>> pairs;
    for(const auto* list:{&unresolved,&missed})
        for(const auto& p:*list)
        {
            auto& entry=pairs.try_emplace(std::minmax(p.bodyA,p.bodyB),std::array<float,4>{0,0,0,0}).first->second;
            const int kind=list==&unresolved?0:2;entry[kind]+=1;entry[kind+1]=std::min(entry[kind+1],p.gap);
        }
    int printed=0;
    for(const auto& [pair,entry]:pairs)
    {
        if(++printed>12) {s.diagnostics+="  ... more pairs\n";break;}
        s.diagnostics+=diagnosticFormat("  PAIR %d-%d unresolved=%d deepest=%.4f missed=%d deepest=%.4f\n",pair.first,pair.second,int(entry[0]),entry[1],int(entry[2]),entry[3]);
    }
    for(auto [list,label]:{std::pair{&unresolved,"UNRESOLVED"},std::pair{&missed,"MISSED"}})
    {
        std::sort(list->begin(),list->end(),[](const auto& a,const auto& b){return a.gap<b.gap;});
        for(size_t i=0;i<list->size()&&i<6;++i) s.diagnostics+=diagnosticFormat("  %s %s\n",label,(*list)[i].text.c_str());
    }
    std::vector<gpu::btGpuXpbdVec> snapshots;
    if(s.diagnosticSnapshots&&s.diagnosticSnapshotCount==s.count)
    {
        snapshots.resize(size_t(State::diagnosticSnapshotStages)*s.count);
        if(!s.check(cuMemcpyDtoH(snapshots.data(),s.diagnosticSnapshots,snapshots.size()*sizeof(snapshots[0])))) snapshots.clear();
    }
    for(size_t i=0;i<unresolved.size()&&i<3;++i) diagnoseConflicts(s,solved,solverGaps,unresolved[i].contact,snapshots);
}
bool enqueueStep(State& s,const gpu::btGpuXpbdStep* config)
{
    if(s.impulseReporting)
    {
        if(!s.check(cuMemsetD8Async(s.impulseKeys,0xff,size_t(s.impulseCapacity)*8,s.stream))||
           !s.check(cuMemsetD8Async(s.impulseSums,0,size_t(s.impulseCapacity)*40,s.stream))||
           !s.check(cuMemsetD32Async(s.impulseCount,0,1,s.stream))||
           !s.check(cuMemsetD32Async(s.impulseOverflow,0,1,s.stream))) return 0;
    }
    float externalDt=config->dt/config->substeps,dt=externalDt/config->iterations;auto gravity=config->gravity;
    float speed=config->settlingSpeed,damping=config->settlingDamping;
    int settlingBegin=config->settlingBegin,settlingEnd=config->settlingEnd?config->settlingEnd:s.count;
    // Diagnostics: contact penetration after a stage (0 forces, 1 material, 2 contacts, 3 attachments, 4 joints).
    auto trace=[&](int k,int stage)
    {
        if(!s.diagnosticsEnabled||!s.diagnosticTrace||!s.vertexCount||k>=State::diagnosticTraceIncrements) return true;
        int slot=k*State::diagnosticTraceStages+stage,triangleCount=s.triangleCount;
        void* args[]={&s.nodes,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,
            &s.count,&s.rigidCount,&s.vertexCount,&triangleCount,&s.clearance,&s.diagnosticTrace,&slot};
        return s.launch(s.traceContacts,16384,args);
    };
    auto snapshot=[&](int k,int stage)
    {
        if(!s.diagnosticsEnabled||!s.diagnosticSnapshots||s.diagnosticSnapshotCount!=s.count||k!=config->substeps*config->iterations-1) return true;
        const size_t bytes=size_t(s.count)*sizeof(gpu::btGpuXpbdVec);
        return s.check(cuMemcpyDtoDAsync(s.diagnosticSnapshots+stage*bytes,s.accumulated,bytes,s.stream));
    };
    for(int k=0;k<config->substeps*config->iterations;++k)
    {
        float forceDt=dt;
        if(k%config->iterations==0 && !s.check(cuMemsetD32Async(s.accumulated,0,s.count*sizeof(gpu::btGpuXpbdVec)/sizeof(unsigned),s.stream))) return 0;
        if(s.rigidCount&&k%config->iterations==0&&!s.check(cuMemcpyDtoDAsync(s.startRigids,s.rigids,size_t(s.rigidCount)*sizeof(gpu::btGpuXpbdRigid),s.stream))) return 0;
        // PhysX TGS prepares contacts before integrating the first increment.
        if(s.vertexCount&&k>0&&k%config->iterations==0)
        {
            if(!discoverSurfaceContacts(s)) return false;
        }
        if(!snapshot(k,0)) return 0;
        float fraction=float(k+1)/float(config->substeps*config->iterations);
        float increment=1.f/float(config->substeps*config->iterations);
        void* driveArgs[]={&s.nodes,&s.targets,&s.driveStart,&s.accumulated,&s.targetCount,&fraction,&increment};
        if(!s.launch(s.drive,s.targetCount,driveArgs)) return 0;
        const bool fast=config->materialMode==1;
        void* copyArgs[]={&s.nodes,&s.copies,&s.copyActive,&s.count,&s.copyLanes};
        int positions=0;
        void* averageArgs[]={&s.nodes,&s.copies,&s.copyActive,&s.accumulated,&s.count,&s.copyLanes,&dt,&positions};
        auto& batches=fast?s.fastBatches:s.batches;
        CUdeviceptr materialNodes=fast?s.copies:s.nodes,materialTets=fast?s.fastTets:s.tets;
        if(s.hasMaterialDamping)
        {
            if(fast&&!s.launch(s.initializeCopies,s.count*s.copyLanes,copyArgs)) return 0;
            for(size_t c=1;c<batches.size();++c)
            {
                int begin=batches[c-1],count=batches[c]-begin;
                void* args[]={&materialNodes,&materialTets,&begin,&count,&dt};
                if(!s.launch(fast?s.dampFast:s.damp,count,args)) return 0;
            }
            if(fast&&!s.launch(s.averageCopies,s.count,averageArgs)) return 0;
        }
        void* predictArgs[]={&s.nodes,&s.forces,&s.accumulated,&s.count,&dt,&gravity,&forceDt,&s.springs,&s.springCount};
        if(!s.launch(s.predict,s.count,predictArgs)) return 0;
        void* rigidArgs[]={&s.rigids,&s.rigidCount,&dt,&gravity};
        if(!s.launch(s.predictRigids,s.rigidCount,rigidArgs)) return 0;
        if(!trace(k,0)||!snapshot(k,1)) return 0;
        if(fast&&!s.launch(s.initializeCopies,s.count*s.copyLanes,copyArgs)) return 0;
        for(size_t c=1;c<batches.size();++c)
        {
            int begin=batches[c-1],count=batches[c]-begin,first=k%config->iterations==0;
            void* args[]={&s.nodes,&s.tets,&s.accumulated,&begin,&count,&dt};
            void* fastArgs[]={&s.copies,&s.fastTets,&s.rotations,&begin,&count,&dt,&first};
            if(!s.launch(fast?s.solveFast:s.solve,count,fast?fastArgs:args)) return 0;
        }
        positions=1;
        if(fast&&!s.launch(s.averageCopies,s.count,averageArgs)) return 0;
        if(!trace(k,1)||!snapshot(k,2)) return 0;
        for(int pass=0;pass<s.contactPasses&&s.vertexCount;++pass)
        {
            if(!s.check(cuMemsetD32Async(s.corrections,0,s.count*sizeof(gpu::btGpuXpbdVec)/sizeof(unsigned),s.stream))||!s.check(cuMemsetD32Async(s.references,0,s.count,s.stream))) return 0;
            if(!resetRigidCorrections(s)) return 0;
            int velocityOnly=0;
            void* countArgs[]={&s.nodes,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.references,&s.clearance,&velocityOnly,&dt};
            if(!s.launch(s.countContacts,16384,countArgs)) return 0;
            void* solveArgs[]={&s.nodes,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.references,&s.corrections,&s.clearance,&velocityOnly,&dt,&s.contactRelaxation};
            if(!s.launch(s.solveContacts,16384,solveArgs)) return 0;
            void* applyArgs[]={&s.nodes,&s.corrections,&s.accumulated,&s.count,&dt};
            if(!s.launch(s.applyContacts,s.count,applyArgs)) return 0;
            void* rigidApply[]={&s.rigids,&s.rigidCount,&dt,&velocityOnly};
            if(!s.launch(s.applyRigidContacts,s.rigidCount,rigidApply)) return 0;
        }
        if(!trace(k,2)||!snapshot(k,3)) return 0;
        for(size_t r=0;r<=s.attachmentRuns.size();++r)
        {
            if(r==s.attachmentForwardRuns&&!s.rigidGroupsHost.empty())
            {
                void* args[]={&s.nodes,&s.rigids,&s.accumulated,&s.rigidGroupAnchors,&s.rigidGroups,&dt};
                if(!s.check(cuLaunchKernel(s.solveRigidAnchorGroups,unsigned(s.rigidGroupsHost.size()),1,1,256,1,1,0,s.stream,args,nullptr))) return 0;
            }
            if(r==s.attachmentRuns.size()) break;
            const auto& run=s.attachmentRuns[r];
            if(run.packed)
            {
                int first=run.first,end=run.end;
                void* args[]={&s.nodes,&s.rigids,&s.accumulated,&s.attachments,&s.attachmentSchedule,&first,&end,&dt};
                if(!s.check(cuLaunchKernel(s.solveAttachmentColors,1,1,1,256,1,1,0,s.stream,args,nullptr))) return 0;
                continue;
            }
            int begin=s.attachmentScheduleHost[2*run.first],count=s.attachmentScheduleHost[2*run.first+1];
            void* args[]={&s.nodes,&s.rigids,&s.accumulated,&s.attachments,&begin,&count,&dt};
            if(!s.launch(s.solveAttachments,count,args)) return 0;
        }
        if(!trace(k,3)) return 0;
        for(size_t c=1;c<s.jointBatches.size();++c)
        {
            int begin=s.jointBatches[c-1],count=s.jointBatches[c]-begin;
            void* args[]={&s.rigids,&s.joints,&begin,&count,&dt};
            if(!s.launch(s.solveJoints,count,args)) return 0;
        }
        if(!trace(k,4)) return 0;
        if((k+1)%config->iterations==0)
        {
            for(int v=0;v<config->velocityIterations && s.vertexCount;++v)
            {
                if(!s.check(cuMemsetD32Async(s.corrections,0,s.count*sizeof(gpu::btGpuXpbdVec)/sizeof(unsigned),s.stream))||!s.check(cuMemsetD32Async(s.references,0,s.count,s.stream))) return 0;
                if(!resetRigidCorrections(s)) return 0;
                int velocityOnly=1;
                void* countArgs[]={&s.nodes,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.references,&s.clearance,&velocityOnly,&dt};
                float relaxation=1;
                void* solveArgs[]={&s.nodes,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.references,&s.corrections,&s.clearance,&velocityOnly,&dt,&relaxation};
                void* applyArgs[]={&s.nodes,&s.corrections,&s.count};
                if(!s.launch(s.countContacts,16384,countArgs)||!s.launch(s.solveContacts,16384,solveArgs)||!s.launch(s.applyContactVelocities,s.count,applyArgs)) return 0;
                void* rigidApply[]={&s.rigids,&s.rigidCount,&dt,&velocityOnly};
                if(!s.launch(s.applyRigidContacts,s.rigidCount,rigidApply)) return 0;
            }
            if(s.impulseReporting && s.vertexCount)
            {
                if(!updateSurface(s)) return false;
                void* args[]={&s.positions,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,
                    &s.impulseKeys,&s.impulseSums,&s.impulseCapacity,&s.impulseOverflow};
                if(!s.launch(s.accumulateContactImpulses,16384,args)) return false;
            }
            void* settleArgs[]={&s.nodes,&s.accumulated,&s.count,&externalDt,&speed,&damping,&settlingBegin,&settlingEnd,&s.failure};
            if(!s.launch(s.settle,s.count,settleArgs)) return 0;
        }
    }
    if(s.impulseReporting)
    {
        void* args[]={&s.maps,&s.triangles,&s.vertexTriangles,&s.impulseKeys,&s.impulseSums,&s.impulseCapacity,&s.impulseReports,&s.impulseCount};
        if(!s.launch(s.finishContactImpulses,s.impulseCapacity,args)) return false;
    }
    void* rigidCheck[]={&s.rigids,&s.rigidCount,&s.failure};
    return s.launch(s.checkRigids,s.rigidCount,rigidCheck);
}
bool sameStep(const gpu::btGpuXpbdStep& a,const gpu::btGpuXpbdStep& b)
{
    // The step structure has alignment padding; comparing its bytes can spuriously rebuild the CUDA graph.
    return a.dt==b.dt&&a.substeps==b.substeps&&a.gravity.x==b.gravity.x&&a.gravity.y==b.gravity.y&&a.gravity.z==b.gravity.z&&
        a.settlingSpeed==b.settlingSpeed&&a.settlingDamping==b.settlingDamping&&a.iterations==b.iterations&&
        a.settlingBegin==b.settlingBegin&&a.settlingEnd==b.settlingEnd&&a.velocityIterations==b.velocityIterations&&a.materialMode==b.materialMode;
}
int step(void* value,const gpu::btGpuXpbdStep* config)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    s.lastImpulseCount=s.lastImpulseOverflow=0;
    if(!config||config->materialMode<0||config->materialMode>1||s.count<=0||!std::isfinite(config->dt)||config->dt<=0||config->substeps<=0||config->substeps>4096||config->iterations<=0||config->iterations>255||config->velocityIterations<0||config->velocityIterations>255||
       !finite(config->gravity)||!std::isfinite(config->settlingSpeed)||config->settlingSpeed<0||
       !std::isfinite(config->settlingDamping)||config->settlingDamping<0||config->settlingBegin<0||config->settlingEnd<0||config->settlingEnd>s.count) { s.error="Invalid step configuration";return 0; }
    int failure=0;
    if(!s.check(cuMemcpyHtoD(s.failure,&failure,sizeof(failure)))) return 0;
    // Captured by value in the graph, which is rebuilt whenever dt, substeps or gravity change.
    s.speculativeDt=config->dt/config->substeps;
    s.speculativeGravity=config->gravity;
    // Diagnostics: the stage trace kernels are part of the captured graph.
    constexpr size_t traceFloats=size_t(3)*State::diagnosticTraceIncrements*State::diagnosticTraceStages;
    if(s.diagnosticsEnabled&&!s.diagnosticTrace&&!s.check(cuMemAlloc(&s.diagnosticTrace,traceFloats*sizeof(float)))) return 0;
    if(s.diagnosticsEnabled&&s.diagnosticSnapshotCount!=s.count)
    {
        if(s.diagnosticSnapshots) cuMemFree(s.diagnosticSnapshots);
        s.diagnosticSnapshots=0;s.diagnosticSnapshotCount=0;s.clearGraph();
        if(!s.check(cuMemAlloc(&s.diagnosticSnapshots,size_t(State::diagnosticSnapshotStages)*s.count*sizeof(gpu::btGpuXpbdVec)))) return 0;
        s.diagnosticSnapshotCount=s.count;
    }
    if(s.graphDiagnostics!=s.diagnosticsEnabled) {s.clearGraph();s.graphDiagnostics=s.diagnosticsEnabled;}
    if(s.diagnosticsEnabled)
    {
        std::vector<float> initial(traceFloats,0.f);
        for(size_t i=1;i<traceFloats;i+=3) initial[i]=std::numeric_limits<float>::max();
        if(!s.check(cuMemcpyHtoD(s.diagnosticTrace,initial.data(),traceFloats*sizeof(float)))) return 0;
    }
    if(!s.graphExec || !sameStep(*config,s.graphConfig))
    {
        struct GraphProgress
        {
            void* user;
            void (*callback)(void*,int);
            ~GraphProgress() { if(callback) callback(user,100); }
        } progress{s.graphProgressUser,s.graphProgressCallback};
        if(progress.callback) progress.callback(progress.user,50);
        s.clearGraph();
        if(!s.check(cuStreamBeginCapture(s.stream,CU_STREAM_CAPTURE_MODE_THREAD_LOCAL))) return 0;
        bool captured=enqueueStep(s,config);
        CUresult end=cuStreamEndCapture(s.stream,&s.graph);
        if(!captured || !s.check(end)) { s.clearGraph();return 0; }
        if(!s.check(cuGraphInstantiateWithFlags(&s.graphExec,s.graph,0))) { s.clearGraph();return 0; }
        s.graphConfig=*config;
    }
    // Preserve the last accepted state on numerical or contact-capacity rejection.
    const size_t rigidBytes=size_t(s.rigidCount)*sizeof(gpu::btGpuXpbdRigid);
    if(rigidBytes&&!s.check(cuMemcpyDtoDAsync(s.acceptedRigids,s.rigids,rigidBytes,s.stream))) return 0;
    const size_t nodeBytes=size_t(s.count)*sizeof(gpu::btGpuXpbdNode);
    const size_t rotationBytes=size_t(s.batches.back())*4*sizeof(float);
    if(config->materialMode==1 && rotationBytes && !s.check(cuMemcpyDtoDAsync(s.acceptedRotations,s.rotations,rotationBytes,s.stream))) return 0;
    if(!s.check(cuMemcpyDtoDAsync(s.acceptedNodes,s.nodes,nodeBytes,s.stream))) return 0;
    float fullDt=config->dt;
    void* startArgs[]={&s.nodes,&s.targets,&s.driveStart,&s.targetCount,&fullDt};
    const bool reuse=s.contactsReady&&!s.targetCount;
    s.contactsReady=false;
    if(!s.launch(s.startDrive,s.targetCount,startArgs)||
       !s.check(cuMemsetD32Async(s.accumulated,0,s.count*sizeof(gpu::btGpuXpbdVec)/sizeof(unsigned),s.stream))) return 0;
    if(rigidBytes&&!s.check(cuMemcpyDtoDAsync(s.startRigids,s.rigids,rigidBytes,s.stream))) return 0;
    // First-substep discovery is shared with the callback query, independent of graph topology.
    if(!reuse&&!discoverSurfaceContacts(s)) return 0;
    // Diagnostics: the surface positions the first substep's contacts were discovered at.
    if(s.diagnosticsEnabled)
    {
        ++s.diagnosticStep;s.diagnosticReused=reuse;
        if(s.vertexCount&&!diagnosticDownloadPositions(s,s.positions,s.diagnosticStartPositions)) return 0;
    }
    if(!s.check(cuGraphLaunch(s.graphExec,s.stream)) || !s.check(cuStreamSynchronize(s.stream))) return 0;
    if(!s.check(cuMemcpyDtoH(&failure,s.failure,sizeof(failure)))) return 0;
    if(failure)
    {
        if(rigidBytes&&!s.check(cuMemcpyDtoDAsync(s.rigids,s.acceptedRigids,rigidBytes,s.stream))) return 0;
        if(config->materialMode==1 && rotationBytes && !s.check(cuMemcpyDtoDAsync(s.rotations,s.acceptedRotations,rotationBytes,s.stream))) return 0;
        if(!s.check(cuMemcpyDtoDAsync(s.nodes,s.acceptedNodes,nodeBytes,s.stream)) ||
           !s.check(cuStreamSynchronize(s.stream))) return 0;
        s.error=(failure==4?"Contact capacity exceeded":(failure==2?"Collision traversal stack overflow":"Nonfinite GPU state"));
        return 0;
    }
    if(s.impulseReporting && (!s.check(cuMemcpyDtoH(&s.lastImpulseCount,s.impulseCount,sizeof(int)))||
        !s.check(cuMemcpyDtoH(&s.lastImpulseOverflow,s.impulseOverflow,sizeof(int))))) return 0;
    if(s.diagnosticsEnabled) diagnoseStep(s,*config);
    return 1;
}
int download(void* value,int count,gpu::btGpuXpbdNode* nodes)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count!=s.count||!nodes) { s.error="Download count mismatch";return 0; }
    return s.check(cuMemcpyDtoH(nodes,s.nodes,count*sizeof(*nodes)));
}
const char* error(void* value) { return value?static_cast<State*>(value)->error.c_str():creationError.c_str(); }
int contacts(void* value,int pairCount,const gpu::btGpuXpbdNotificationPair* pairs,int* outputCount)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    s.contactsReady=false;
    if(pairCount<0||(pairCount&&!pairs)||!outputCount)
        {s.error="Invalid GPU notification query";return 0;}
    s.lastReportCount=0;*outputCount=0;if(!s.vertexCount) return 1;
    if(!s.reports&&!s.check(cuMemAlloc(&s.reports,size_t(s.contactCapacity)*sizeof(gpu::btGpuXpbdContactReport)))) return 0;
    if(!s.reportCount&&!s.check(cuMemAlloc(&s.reportCount,sizeof(int)))) return 0;
    for(int i=0;i<pairCount;++i) if(pairs[i].bodyA<0||pairs[i].bodyB<0||pairs[i].bodyA==pairs[i].bodyB)
        {s.error="Invalid notification body IDs";return 0;}
    // One block per source-body triangle range, instead of the overflowing pairs x whole-scene product.
    std::vector<std::array<int,3>> jobs;
    for(int i=0;i<pairCount;++i)
    {
        const auto range=s.notificationTriangleRanges.find(pairs[i].bodyA);
        if(range==s.notificationTriangleRanges.end()) continue;
        for(int first=range->second.first;first<range->second.second;)
        {
            const int end=first+std::min(128,range->second.second-first);
            jobs.push_back({i,first,end});first=end;
        }
    }
    if(jobs.size()>2147483647u) {s.error="GPU notification work capacity exceeded";return 0;}
    if(jobs.size()>s.notificationJobCapacity)
    {
        CUdeviceptr replacement=0;
        if(!s.check(cuMemAlloc(&replacement,jobs.size()*sizeof(jobs[0])))) return 0;
        if(s.notificationJobs) cuMemFree(s.notificationJobs);
        s.notificationJobs=replacement;s.notificationJobCapacity=jobs.size();
    }
    if(!jobs.empty()&&!s.check(cuMemcpyHtoD(s.notificationJobs,jobs.data(),jobs.size()*sizeof(jobs[0])))) return 0;
    if(pairCount>s.notificationCapacity)
    {
        if(s.notificationPairs) cuMemFree(s.notificationPairs);s.notificationPairs=0;
        if(s.notificationWinners) cuMemFree(s.notificationWinners);s.notificationWinners=0;
        s.notificationCapacity=0;
        if(!s.check(cuMemAlloc(&s.notificationPairs,size_t(pairCount)*sizeof(*pairs)))||
           !s.check(cuMemAlloc(&s.notificationWinners,size_t(pairCount)*sizeof(unsigned long long)))) return 0;
        s.notificationCapacity=pairCount;
    }
    if(pairCount&&(!s.check(cuMemcpyHtoD(s.notificationPairs,pairs,size_t(pairCount)*sizeof(*pairs)))||
        !s.check(cuMemsetD32Async(s.notificationWinners,0xffffffff,2*pairCount,s.stream)))) return 0;
    if(s.rigidCount&&!s.check(cuMemcpyDtoDAsync(s.startRigids,s.rigids,size_t(s.rigidCount)*sizeof(gpu::btGpuXpbdRigid),s.stream))) return 0;
    if(!s.check(cuMemsetD32Async(s.failure,0,1,s.stream))||!s.check(cuMemsetD32Async(s.reportCount,0,1,s.stream))||
       !s.check(cuMemsetD32Async(s.accumulated,0,s.count*sizeof(gpu::btGpuXpbdVec)/sizeof(unsigned),s.stream))||
       !discoverSurfaceContacts(s)) return 0;
    void* reportArgs[]={&s.positions,&s.maps,&s.triangles,&s.vertexTriangles,&s.contactCache,&s.contactCount,&s.reports,&s.reportCount,&s.contactCapacity,&s.failure};
    if(!s.launch(s.reportContacts,s.contactCapacity,reportArgs)) return 0;
    if(!jobs.empty())
    {
        // Per-body bounds let the notification kernel skip pairs and triangles that cannot touch.
        if(!s.bodyBoxes&&!s.notificationTriangleRanges.empty())
        {
            std::vector<std::array<int,3>> boundJobs;
            for(const auto& [body,range]:s.notificationTriangleRanges)
                for(int first=range.first;first<range.second;first+=1024) boundJobs.push_back({body,first,std::min(first+1024,range.second)});
            const int boxCount=s.notificationTriangleRanges.rbegin()->first+1;
            if(!s.copy(s.bodyBoundJobs,boundJobs.data(),boundJobs.size()*sizeof(boundJobs[0]))||
               !s.check(cuMemAlloc(&s.bodyBoxes,size_t(boxCount)*6*sizeof(float)))) return 0;
            s.bodyBoundJobCount=int(boundJobs.size());s.bodyBoxCount=boxCount;
        }
        void* resetArgs[]={&s.bodyBoxes,&s.bodyBoxCount};
        void* boundArgs[]={&s.positions,&s.triangles,&s.bodyBoundJobs,&s.bodyBoxes};
        if(!s.launch(s.resetBodyBounds,s.bodyBoxCount,resetArgs)||
           (s.bodyBoundJobCount&&!s.check(cuLaunchKernel(s.bodyBounds,unsigned(s.bodyBoundJobCount),1,1,128,1,1,0,s.stream,boundArgs,nullptr)))) return 0;
    }
    void* notificationArgs[]={&s.maps,&s.positions,&s.triangles,&s.tree,&s.boxes,&s.notificationPairs,&s.notificationJobs,&s.notificationWinners,&s.reports,&s.reportCount,&s.contactCapacity,&s.failure,&s.bodyBoxes,&s.bodyBoxCount};
    if(!jobs.empty()&&!s.check(cuLaunchKernel(s.reportNotifications,static_cast<unsigned>(jobs.size()),1,1,128,1,1,0,s.stream,notificationArgs,nullptr))) return 0;
    void* finishArgs[]={&s.positions,&s.triangles,&s.notificationPairs,&pairCount,&s.notificationWinners,&s.reports,&s.reportCount,&s.contactCapacity,&s.failure};
    if(!s.launch(s.finishNotifications,pairCount,finishArgs)||!s.check(cuStreamSynchronize(s.stream))) return 0;
    int failure=0;
    if(!s.check(cuMemcpyDtoH(&failure,s.failure,sizeof(failure)))||!s.check(cuMemcpyDtoH(&s.lastReportCount,s.reportCount,sizeof(int)))) return 0;
    if(failure||s.lastReportCount>s.contactCapacity) {s.error=failure==4?"GPU callback contact capacity exceeded":failure==2?"GPU callback traversal stack overflow":"Nonfinite GPU callback contact witness";return 0;}
    s.contactNodes.resize(s.count);s.contactRigids.resize(s.rigidCount);
    if(!s.check(cuMemcpyDtoH(s.contactNodes.data(),s.nodes,size_t(s.count)*sizeof(gpu::btGpuXpbdNode)))||
       (s.rigidCount&&!s.check(cuMemcpyDtoH(s.contactRigids.data(),s.rigids,size_t(s.rigidCount)*sizeof(gpu::btGpuXpbdRigid))))) return 0;
    s.contactsReady=true;
    *outputCount=s.lastReportCount;return 1;
}
int downloadContacts(void* value,int count,gpu::btGpuXpbdContactReport* output)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count!=s.lastReportCount||(count&&!output)) {s.error="Invalid GPU callback report download";return 0;}
    return !count||s.check(cuMemcpyDtoH(output,s.reports,size_t(count)*sizeof(*output)));
}
int enableContactImpulses(void* value,int enabled)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(bool(enabled)==s.impulseReporting) return 1;
    s.clearGraph();s.lastImpulseCount=s.lastImpulseOverflow=0;
    if(enabled && !s.impulseKeys)
    {
        int capacity=1024;
        while(capacity<s.contactCapacity && size_t(capacity)<8*(size_t(s.vertexCount)+s.triangleCount)) capacity*=2;
        CUdeviceptr keys=0,sums=0,reports=0,count=0,overflow=0;
        if(!s.check(cuMemAlloc(&keys,size_t(capacity)*8))||!s.check(cuMemAlloc(&sums,size_t(capacity)*40))||
           !s.check(cuMemAlloc(&reports,size_t(capacity)*sizeof(gpu::btGpuXpbdContactImpulse)))||
           !s.check(cuMemAlloc(&count,4))||!s.check(cuMemAlloc(&overflow,4)))
        {for(auto p:{keys,sums,reports,count,overflow}) if(p) cuMemFree(p);return 0;}
        s.impulseKeys=keys;s.impulseSums=sums;s.impulseReports=reports;s.impulseCount=count;s.impulseOverflow=overflow;s.impulseCapacity=capacity;
    }
    s.impulseReporting=bool(enabled);return 1;
}
int contactImpulses(void* value,int* count,gpu::btGpuXpbdContactImpulse* output,int capacity)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(!count||capacity<0||(output&&capacity<s.lastImpulseCount)) {s.error="Invalid contact impulse download";return 0;}
    *count=0;
    if(s.lastImpulseOverflow) {s.error="GPU contact impulse reporting capacity exceeded";return 0;}
    *count=s.lastImpulseCount;
    return !output||!s.lastImpulseCount||s.check(cuMemcpyDtoH(output,s.impulseReports,size_t(s.lastImpulseCount)*sizeof(*output)));
}
void setGraphProgressCallback(void* value,void* user,void (*callback)(void*,int))
{
    auto& s=*static_cast<State*>(value);
    s.graphProgressUser=user;s.graphProgressCallback=callback;
}
const gpu::btGpuXpbdTgsApi api={create,destroy,upload,forces,step,download,error,surface,surfacePositions,embed,targets,disabledPairs,updateNodes,friction,springs,rigids,downloadRigids,attachments,updateRigids,joints,selfCollision,contacts,downloadContacts,enableContactImpulses,contactImpulses,setGraphProgressCallback,bodyFilters};
}
const gpu::btGpuXpbdTgsApi* gpuApi()
{
    return &api;
}
// Temporary penetration diagnostics, outside the versioned API: enables them for the following steps and returns
// the text collected since the previous call. The text stays valid until the next call.
extern "C" __declspec(dllexport) const char* btGpuXpbdTgsTakeDiagnostics(void* value,int enabled)
{
    if(!value) return "";
    auto& s=*static_cast<State*>(value);
    s.diagnosticsEnabled=enabled!=0;
    s.takenDiagnostics=std::move(s.diagnostics);s.diagnostics.clear();
    return s.takenDiagnostics.c_str();
}
