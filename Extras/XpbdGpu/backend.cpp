#include "device_types.h"
#include "xpbd_ptx.h"
#include <cuda.h>
#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#endif
#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <numeric>
#include <string>
#include <vector>
#include <array>
#include <map>
#include <unordered_map>
#include <utility>

namespace
{
struct State
{
    CUdevice device=0;
    int ordinal=0;
    std::string devices;
    CUcontext context=nullptr;
    CUmodule module=nullptr;
    CUstream stream=nullptr;
    // One captured step per configuration, so automatic substep changes reuse graphs instead of recapturing them.
    struct Graph { CUgraph graph=nullptr;CUgraphExec exec=nullptr;gpu::btGpuXpbdStep config={}; };
    static constexpr size_t maxGraphs=4;
    std::vector<Graph> graphs;
    void* graphProgressUser=nullptr;
    void (*graphProgressCallback)(void*,int)=nullptr;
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
    // Soft-to-soft attachments, solved in parallel with node mass split by references (attachments per node).
    CUfunction solveSplitAttachments=nullptr,applySplitAttachments=nullptr;
    CUdeviceptr splitAttachments=0,splitReferences=0,splitNodes=0,splitDeltas=0;int splitAttachmentCount=0,splitNodeCount=0;
    std::vector<int> splitReferencesHost;
    void clearSplitAttachments()
    {
        for(auto p:{splitAttachments,splitReferences,splitNodes,splitDeltas}) if(p) cuMemFree(p);
        splitAttachments=splitReferences=splitNodes=splitDeltas=0;splitAttachmentCount=splitNodeCount=0;splitReferencesHost.clear();
    }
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
    CUfunction clearSides=nullptr,startSides=nullptr,swapSides=nullptr;
    CUfunction limitVertexMotion=nullptr,limitTriangleMotion=nullptr,applyMotionLimit=nullptr,clearPlanes=nullptr,applyRigidLimit=nullptr,applyNormalLimit=nullptr;
    CUdeviceptr limitNormals=0;
    // TEMPORARY SWITCH: BT_GPU_XPBD_NORMAL_CLIP=0 clips a node's whole motion, not only along its tightest plane.
    static inline const bool normalClip=[]{const char* v=std::getenv("BT_GPU_XPBD_NORMAL_CLIP");return !v||std::string(v)!="0";}();
    // TEMPORARY SWITCH: normal clip passes; a node in an inside corner needs one per face, each taking its tightest plane.
    static inline const int normalPasses=[]{const char* v=std::getenv("BT_GPU_XPBD_NORMAL_PASSES");return v?std::atoi(v):3;}();
    // TEMPORARY SWITCH: BT_GPU_XPBD_PROJECTION_PASSES, projection passes before the clip factors.
    static inline const int projectionPasses=[]{const char* v=std::getenv("BT_GPU_XPBD_PROJECTION_PASSES");return v?std::atoi(v):2;}();
    CUfunction projectVertexMotion=nullptr,projectTriangleMotion=nullptr,applyProjection=nullptr,applyRigidProjection=nullptr;
    CUdeviceptr projectionSums=0,projectionCounts=0,rigidProjectionSums=0,rigidProjectionCounts=0;
    CUfunction measureShift=nullptr,decideSearch=nullptr,recordSearch=nullptr;
    CUfunction listVertexCandidates=nullptr,testVertexCandidates=nullptr,listTriangleCandidates=nullptr,testTriangleCandidates=nullptr,triangleCandidatePlanes=nullptr;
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
    // Surface subsets that move: frozen parts (static rigids at rest) keep positions, motion and boxes between substeps.
    CUfunction partitionVertices=nullptr,partitionLeaves=nullptr,countMovingChildren=nullptr;
    CUdeviceptr frozenRigids=0,partitionCounts=0,movingChildren=0;
    CUdeviceptr movingVertices=0,queriedVertices=0,volumeVertices=0,movingLeaves=0,movingTriangles=0;
    int movingVertexCount=0,queriedVertexCount=0,volumeVertexCount=0,movingLeafCount=0;
    std::vector<char> frozen;std::vector<gpu::btGpuXpbdRigid> frozenStates;
    bool partitionStale=true,frozenStale=true;
    void clearPartition()
    {
        for(auto p:{frozenRigids,partitionCounts,movingChildren,movingVertices,queriedVertices,volumeVertices,movingLeaves,movingTriangles,vertexRanges,triangleRanges,searchBuilt}) if(p) cuMemFree(p);
        frozenRigids=partitionCounts=movingChildren=movingVertices=queriedVertices=volumeVertices=movingLeaves=movingTriangles=vertexRanges=triangleRanges=searchBuilt=0;
        movingVertexCount=queriedVertexCount=volumeVertexCount=movingLeafCount=0;frozen.clear();frozenStates.clear();
        partitionStale=frozenStale=true;
    }
    CUdeviceptr contactCache=0,contactCount=0,references=0;
    int contactCapacity=1048576;
    // Contact sidedness: surface positions at the last discovery and two pair-side tables (see pairSide in kernels.cu);
    // the backup holds them at the start of a step that may be rolled back.
    CUdeviceptr previousPositions=0,sides=0,sideUsed=0,sideState=0,sidesBackup=0,sideUsedBackup=0,sideStateBackup=0,previousBackup=0;
    int sideCapacity=0;
    bool sidedness=[]{const char* value=std::getenv("BT_GPU_XPBD_CONTACT_SIDEDNESS");return value&&std::string(value)!="0";}();
    // TEMPORARY SWITCH: motion limit (see Limit in kernels.cu), 1 on every step (default), 0 off, 2 only to repeat a step the
    // depth check rejected. Node positions at the last search, the planes it found, a factor per node and the device-side on flag.
    // Read from the process environment: the C runtime's copy misses changes made after this library loaded.
    int motionLimit=[]
    {
#ifdef _WIN32
        char value[16]={};return GetEnvironmentVariableA("BT_GPU_XPBD_MOTION_LIMIT",value,sizeof(value))?std::atoi(value):1;
#else
        const char* value=std::getenv("BT_GPU_XPBD_MOTION_LIMIT");return value?std::atoi(value):1;
#endif
    }();
    CUdeviceptr limitStart=0,limitFactors=0,limitStats=0,limitFlag=0,vertexPlanes=0,vertexPlaneCounts=0,vertexIso=0;
    CUdeviceptr trianglePlanes=0,trianglePlaneCounts=0,triangleIso=0,rigidFactors=0,vertexSlots=0,triangleSlots=0;
    struct LimitArgs { CUdeviceptr vertexPlanes,vertexPlaneCounts,vertexIso,trianglePlanes,trianglePlaneCounts,triangleIso,rigidFactors,vertexSlots,triangleSlots,flag;
        float radius,front,allowance,band,slack; };
    // TEMPORARY SWITCH: BT_GPU_XPBD_LIMIT_SLACK=1 adds slack to the clip factors (see planeBudget in kernels.cu).
    static inline const bool limitSlack=[]{const char* v=std::getenv("BT_GPU_XPBD_LIMIT_SLACK");return v&&std::string(v)=="1";}();
    CUfunction fillSlots=nullptr;
    // Plane storage for the moving points and triangles, after each partition of the surface.
    bool allocatePlanes(int vertices,int triangles)
    {
        for(auto p:{vertexPlanes,vertexPlaneCounts,vertexIso,trianglePlanes,trianglePlaneCounts,triangleIso}) if(p) cuMemFree(p);
        vertexPlanes=vertexPlaneCounts=vertexIso=trianglePlanes=trianglePlaneCounts=triangleIso=0;
        constexpr size_t planeBytes=16*16; // limitPlanes planes of 16 bytes (kernels.cu)
        vertices=std::max(vertices,1);triangles=std::max(triangles,1);
        return check(cuMemAlloc(&vertexPlanes,size_t(vertices)*planeBytes))&&check(cuMemAlloc(&vertexPlaneCounts,size_t(vertices)*4))&&
            check(cuMemAlloc(&vertexIso,size_t(vertices)*4))&&check(cuMemAlloc(&trianglePlanes,size_t(triangles)*planeBytes))&&
            check(cuMemAlloc(&trianglePlaneCounts,size_t(triangles)*4))&&check(cuMemAlloc(&triangleIso,size_t(triangles)*4))&&
            // Every slot free: a budget of freePlane (kernels.cu addPlane), the directions unread until claimed.
            check(cuMemsetD32(vertexPlanes,0x7fc00000u,size_t(vertices)*planeBytes/4))&&check(cuMemsetD32(trianglePlanes,0x7fc00000u,size_t(triangles)*planeBytes/4))&&
            check(cuMemsetD32(vertexPlaneCounts,0,size_t(vertices)))&&check(cuMemsetD32(trianglePlaneCounts,0,size_t(triangles)));
    }
    LimitArgs limitArgs() const
    {
        if(!motionLimit) return {};
        // Unlisted faces lie beyond the margin and half the skin; a point deeper than three margins is on a solid's far side.
        return {vertexPlanes,vertexPlaneCounts,vertexIso,trianglePlanes,trianglePlaneCounts,triangleIso,rigidFactors,vertexSlots,triangleSlots,limitFlag,
            margin+(searchSkin>0?.5f*searchSkin:5*margin),3*margin,.25f*margin,.5f*margin,limitSlack?.25f*margin:0.f};
    }
    bool setLimit(bool on) { return !limitFlag||check(cuMemsetD32Async(limitFlag,on?1:0,1,stream)); }
    // Candidate lists of the step's contact searches (see decideSearch in kernels.cu): per query ranges into candidates,
    // each moving point's swept segment when they were built, and the device-side search state.
    CUdeviceptr candidates=0,vertexRanges=0,triangleRanges=0,searchBuilt=0,searchState=0;
    int candidateCapacity=8388608;
    // Lists hold the pairs within the margin grown by this many margins; half of it is the motion they stay valid for.
    static constexpr float searchSkinMargins=10;
    float searchSkin=0;
    // Lists must be rebuilt after anything moves outside the measured points or the pairs that may collide change.
    float acceptedPenetration=0; // Reference for penetration over the tolerance (see step).
    bool invalidateSearch() { return !searchState||check(cuMemsetD32Async(searchState+2*sizeof(int),0,1,stream)); }
    int count=0;
    int vertexCount=0,triangleCount=0,treeCount=0;
    float margin=0,clearance=0;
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
        rigids=acceptedRigids=attachments=startRigids=rigidImpulse=rigidTorqueImpulse=rigidReferences=0;rigidCount=0;attachmentBatches.clear();clearAttachmentSchedule();clearRigidGroups();clearSplitAttachments();
        for(auto p:{copies,copyActive,fastTets,rotations,acceptedRotations}) if(p) cuMemFree(p);
        copies=copyActive=fastTets=rotations=acceptedRotations=0;copyLanes=0;fastBatches.clear();
        for(auto p:{nodes,tets,forces,failure,targets,driveStart,inverseMasses,accumulated,acceptedNodes,springs}) if(p) cuMemFree(p);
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
        for(auto p:{maps,positions,triangles,tree,leaves,boxes,ready,corrections,contactCache,contactCount,references,motion,candidates,searchState}) if(p) cuMemFree(p);
        contactCache=contactCount=references=motion=candidates=searchState=0;
        for(auto p:{previousPositions,sides,sideUsed,sideState,sidesBackup,sideUsedBackup,sideStateBackup,previousBackup}) if(p) cuMemFree(p);
        for(auto p:{limitStart,limitFactors,limitNormals,limitStats,limitFlag,vertexPlanes,vertexPlaneCounts,vertexIso,trianglePlanes,trianglePlaneCounts,triangleIso,rigidFactors,vertexSlots,triangleSlots,
            projectionSums,projectionCounts,rigidProjectionSums,rigidProjectionCounts}) if(p) cuMemFree(p);
        limitStart=limitFactors=limitNormals=limitStats=limitFlag=vertexPlanes=vertexPlaneCounts=vertexIso=trianglePlanes=trianglePlaneCounts=triangleIso=rigidFactors=vertexSlots=triangleSlots=0;
        projectionSums=projectionCounts=rigidProjectionSums=rigidProjectionCounts=0;
        previousPositions=sides=sideUsed=sideState=sidesBackup=sideUsedBackup=sideStateBackup=previousBackup=0;sideCapacity=0;
        maps=positions=triangles=tree=leaves=boxes=ready=corrections=0;vertexCount=triangleCount=treeCount=0;
        clearPartition();
    }
    void clearGraph()
    {
        for(auto& g:graphs) destroyGraph(g);
        graphs.clear();
    }
    static void destroyGraph(Graph& g)
    {
        if(g.exec) cuGraphExecDestroy(g.exec);
        if(g.graph) cuGraphDestroy(g.graph);
        g.exec=nullptr;g.graph=nullptr;
    }
    // Pairs a filter change exposes may already overlap: the next discovery gives new pairs the front, as without history.
    bool forgetSides() { return !sideState||check(cuMemsetD32Async(sideState+3*sizeof(int),0,1,stream)); }
    size_t sideBytes() const { return size_t(2)*sideCapacity*16; }
    size_t sideUsedBytes() const { return size_t(2)*sideCapacity*sizeof(int); }
    bool backupSides()
    {
        return !sides||(check(cuMemcpyDtoDAsync(sidesBackup,sides,sideBytes(),stream))&&check(cuMemcpyDtoDAsync(sideUsedBackup,sideUsed,sideUsedBytes(),stream))&&
            check(cuMemcpyDtoDAsync(sideStateBackup,sideState,4*sizeof(int),stream))&&
            check(cuMemcpyDtoDAsync(previousBackup,previousPositions,size_t(vertexCount)*sizeof(gpu::btGpuXpbdVec),stream)));
    }
    bool restoreSides()
    {
        return !sides||(check(cuMemcpyDtoDAsync(sides,sidesBackup,sideBytes(),stream))&&check(cuMemcpyDtoDAsync(sideUsed,sideUsedBackup,sideUsedBytes(),stream))&&
            check(cuMemcpyDtoDAsync(sideState,sideStateBackup,4*sizeof(int),stream))&&
            check(cuMemcpyDtoDAsync(previousPositions,previousBackup,size_t(vertexCount)*sizeof(gpu::btGpuXpbdVec),stream)));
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
thread_local std::string creationError,creationDevices;
// Lists devices with the PCI location Task Manager shows, since CUDA orders them fastest first.
std::string describeDevices(int count,int used)
{
    std::string text=std::to_string(count)+" CUDA device"+(count==1?"":"s");
    for(int i=0;i<count;++i)
    {
        CUdevice device=0;char name[256]={};int bus=-1,slot=-1;size_t memory=0;
        if(cuDeviceGet(&device,i)!=CUDA_SUCCESS) continue;
        cuDeviceGetName(name,sizeof(name),device);cuDeviceTotalMem(&memory,device);
        cuDeviceGetAttribute(&bus,CU_DEVICE_ATTRIBUTE_PCI_BUS_ID,device);cuDeviceGetAttribute(&slot,CU_DEVICE_ATTRIBUTE_PCI_DEVICE_ID,device);
        text+=(i?"; ":": ")+std::to_string(i)+" = "+name+" (PCI bus "+std::to_string(bus)+", device "+std::to_string(slot)+", "+std::to_string(memory>>20)+" MB)";
        if(i==used) text+=" [in use]";
    }
    for(const char* variable:{"CUDA_VISIBLE_DEVICES","CUDA_DEVICE_ORDER"})
        if(const char* value=std::getenv(variable)) text+=std::string("; ")+variable+"="+value;
    return text;
}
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
        cuDevicePrimaryCtxRelease(s.device);
    }
    delete &s;
}
void* create(int ordinal)
{
    auto* s=new State;
    int deviceCount=0;
    bool deviceFound=s->check(cuInit(0)) && s->check(cuDeviceGetCount(&deviceCount));
    if(deviceFound && (ordinal<0||deviceCount==0))
    {
        s->error=ordinal<0?"Invalid CUDA device "+std::to_string(ordinal):std::string("No CUDA device available");
        deviceFound=false;
    }
    // A missing device falls back to the first one; device() reports the one in use.
    s->ordinal=ordinal<deviceCount?ordinal:0;
    if(deviceFound) s->devices=describeDevices(deviceCount,s->ordinal);
    if(deviceFound && s->check(cuDeviceGet(&s->device,s->ordinal)) && s->check(cuDevicePrimaryCtxRetain(&s->context,s->device)))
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
           s->check(cuModuleGetFunction(&s->solveSplitAttachments,s->module,"solveSplitAttachments")) &&
           s->check(cuModuleGetFunction(&s->applySplitAttachments,s->module,"applySplitAttachments")) &&
           s->check(cuModuleGetFunction(&s->partitionVertices,s->module,"partitionVertices")) &&
           s->check(cuModuleGetFunction(&s->partitionLeaves,s->module,"partitionLeaves")) &&
           s->check(cuModuleGetFunction(&s->countMovingChildren,s->module,"countMovingChildren")) &&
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
           s->check(cuModuleGetFunction(&s->clearSides,s->module,"clearSides")) &&
           s->check(cuModuleGetFunction(&s->limitVertexMotion,s->module,"limitVertexMotion")) &&
           s->check(cuModuleGetFunction(&s->projectVertexMotion,s->module,"projectVertexMotion")) &&
           s->check(cuModuleGetFunction(&s->projectTriangleMotion,s->module,"projectTriangleMotion")) &&
           s->check(cuModuleGetFunction(&s->applyProjection,s->module,"applyProjection")) &&
           s->check(cuModuleGetFunction(&s->applyRigidProjection,s->module,"applyRigidProjection")) &&
           s->check(cuModuleGetFunction(&s->limitTriangleMotion,s->module,"limitTriangleMotion")) &&
           s->check(cuModuleGetFunction(&s->applyMotionLimit,s->module,"applyMotionLimit")) &&
           s->check(cuModuleGetFunction(&s->applyNormalLimit,s->module,"applyNormalLimit")) &&
           s->check(cuModuleGetFunction(&s->clearPlanes,s->module,"clearPlanes")) &&
           s->check(cuModuleGetFunction(&s->fillSlots,s->module,"fillSlots")) &&
           s->check(cuModuleGetFunction(&s->applyRigidLimit,s->module,"applyRigidLimit")) &&
           s->check(cuModuleGetFunction(&s->startSides,s->module,"startSides")) &&
           s->check(cuModuleGetFunction(&s->swapSides,s->module,"swapSides")) &&
           s->check(cuModuleGetFunction(&s->measureShift,s->module,"measureShift")) &&
           s->check(cuModuleGetFunction(&s->decideSearch,s->module,"decideSearch")) &&
           s->check(cuModuleGetFunction(&s->recordSearch,s->module,"recordSearch")) &&
           s->check(cuModuleGetFunction(&s->listVertexCandidates,s->module,"listVertexCandidates")) &&
           s->check(cuModuleGetFunction(&s->testVertexCandidates,s->module,"testVertexCandidates")) &&
           s->check(cuModuleGetFunction(&s->listTriangleCandidates,s->module,"listTriangleCandidates")) &&
           s->check(cuModuleGetFunction(&s->testTriangleCandidates,s->module,"testTriangleCandidates")) &&
           s->check(cuModuleGetFunction(&s->triangleCandidatePlanes,s->module,"triangleCandidatePlanes")) &&
           s->check(cuModuleGetFunction(&s->countContacts,s->module,"countContacts")) &&
           s->check(cuModuleGetFunction(&s->solveContacts,s->module,"solveContacts")) &&
           s->check(cuModuleGetFunction(&s->applyContacts,s->module,"applyContacts")) &&
           s->check(cuModuleGetFunction(&s->applyContactVelocities,s->module,"applyContactVelocities")) &&
           s->check(cuModuleGetFunction(&s->embed,s->module,"embed")) &&
           s->check(cuModuleGetFunction(&s->startDrive,s->module,"startDrive")) &&
           s->check(cuModuleGetFunction(&s->drive,s->module,"drive")) &&
           s->check(cuModuleGetFunction(&s->releaseDrive,s->module,"releaseDrive"))) return s;
    }
    creationError=s->error;creationDevices=s->devices;destroy(s);return nullptr;
}
bool finite(gpu::btGpuXpbdVec v) { return std::isfinite(v.x)&&std::isfinite(v.y)&&std::isfinite(v.z); }
bool sameVector(gpu::btGpuXpbdVec a,gpu::btGpuXpbdVec b) { return a.x==b.x&&a.y==b.y&&a.z==b.z; }
bool stillRigid(const gpu::btGpuXpbdRigid& r)
{
    constexpr gpu::btGpuXpbdVec zero={0,0,0};
    return r.inverseMass==0&&sameVector(r.linearVelocity,zero)&&sameVector(r.angularVelocity,zero);
}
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
    return s.check(cuMemcpyHtoD(s.nodes,nodes,size_t(count)*sizeof(*nodes))) &&
        s.check(cuMemcpyHtoD(s.inverseMasses,masses.data(),masses.size()*sizeof(float)));
}
// Frozen vertices keep the positions of the last refresh.
bool updateSurface(State& s)
{
    void* args[]={&s.nodes,&s.maps,&s.positions,&s.movingVertices,&s.movingVertexCount};
    return s.launch(s.skin,s.movingVertexCount,args);
}
// Splits the surface into frozen and moving parts; a counting pass sizes the moving lists.
bool partitionSurface(State& s)
{
    std::vector<gpu::btGpuXpbdRigid> states(s.rigidCount);
    if(s.rigidCount&&!s.check(cuMemcpyDtoH(states.data(),s.rigids,states.size()*sizeof(states[0])))) return 0;
    std::vector<int> frozen(s.rigidCount);
    for(int i=0;i<s.rigidCount;++i) frozen[i]=stillRigid(states[i]);
    if((!s.frozenRigids&&s.rigidCount&&!s.check(cuMemAlloc(&s.frozenRigids,size_t(s.rigidCount)*sizeof(int))))||
       (!s.partitionCounts&&!s.check(cuMemAlloc(&s.partitionCounts,4*sizeof(int))))||
       (!s.movingChildren&&!s.check(cuMemAlloc(&s.movingChildren,size_t(s.treeCount))))||
       (s.rigidCount&&!s.check(cuMemcpyHtoD(s.frozenRigids,frozen.data(),frozen.size()*sizeof(int))))) return 0;
    int counts[4]={};
    // ready serves as the moving-node marks here; the refresh that follows resets it.
    const auto run=[&](int fill)
    {
        void* vertexArgs[]={&s.maps,&s.incident,&s.frozenRigids,&s.volumeBodies,&s.volumeCount,&s.vertexCount,
            &s.movingVertices,&s.queriedVertices,&s.volumeVertices,&s.partitionCounts,&fill};
        void* leafArgs[]={&s.maps,&s.triangles,&s.tree,&s.leaves,&s.frozenRigids,&s.triangleCount,
            &s.movingLeaves,&s.movingTriangles,&s.ready,&s.partitionCounts,&fill};
        return s.check(cuMemsetD32Async(s.partitionCounts,0,4,s.stream))&&s.check(cuMemsetD32Async(s.ready,0,s.treeCount,s.stream))&&
            s.launch(s.partitionVertices,s.vertexCount,vertexArgs)&&s.launch(s.partitionLeaves,s.triangleCount,leafArgs)&&
            s.check(cuStreamSynchronize(s.stream))&&s.check(cuMemcpyDtoH(counts,s.partitionCounts,sizeof(counts)));
    };
    if(!run(0)) return 0;
    s.clearGraph();
    for(auto p:{s.movingVertices,s.queriedVertices,s.volumeVertices,s.movingLeaves,s.movingTriangles,s.vertexRanges,s.triangleRanges,s.searchBuilt}) if(p) cuMemFree(p);
    s.movingVertices=s.queriedVertices=s.volumeVertices=s.movingLeaves=s.movingTriangles=s.vertexRanges=s.triangleRanges=s.searchBuilt=0;
    s.movingVertexCount=s.queriedVertexCount=s.volumeVertexCount=s.movingLeafCount=0;
    const auto allocate=[&](CUdeviceptr& p,int n) { return !n||s.check(cuMemAlloc(&p,size_t(n)*sizeof(int))); };
    if(!allocate(s.movingVertices,counts[0])||!allocate(s.queriedVertices,counts[1])||!allocate(s.volumeVertices,counts[2])||
       !allocate(s.movingLeaves,counts[3])||!allocate(s.movingTriangles,counts[3])||!run(1)) return 0;
    void* childArgs[]={&s.tree,&s.ready,&s.movingChildren,&s.treeCount};
    if(!s.launch(s.countMovingChildren,s.treeCount,childArgs)) return 0;
    s.movingVertexCount=counts[0];s.queriedVertexCount=counts[1];s.volumeVertexCount=counts[2];s.movingLeafCount=counts[3];
    if(s.motionLimit)
    {
        void* vertexArgs[]={&s.movingVertices,&s.movingVertexCount,&s.vertexSlots};void* triangleArgs[]={&s.movingTriangles,&s.movingLeafCount,&s.triangleSlots};
        if(!s.allocatePlanes(counts[0],counts[3])||!s.check(cuMemsetD32Async(s.vertexSlots,0xffffffff,s.vertexCount,s.stream))||
           !s.check(cuMemsetD32Async(s.triangleSlots,0xffffffff,std::max(s.triangleCount,1),s.stream))||
           !s.launch(s.fillSlots,s.movingVertexCount,vertexArgs)||!s.launch(s.fillSlots,s.movingLeafCount,triangleArgs)) return 0;
    }
    if(s.searchState&&((counts[1]&&!s.check(cuMemAlloc(&s.vertexRanges,size_t(counts[1])*sizeof(int)*2)))||
       (counts[3]&&!s.check(cuMemAlloc(&s.triangleRanges,size_t(counts[3])*sizeof(int)*2)))||
       (counts[0]&&!s.check(cuMemAlloc(&s.searchBuilt,size_t(counts[0])*2*sizeof(gpu::btGpuXpbdVec))))||!s.invalidateSearch())) return 0;
    s.frozen.assign(frozen.begin(),frozen.end());s.frozenStates=std::move(states);
    s.partitionStale=false;s.frozenStale=true;return 1;
}
// Recomputes every surface position, motion and box, frozen ones included.
bool refreshSurface(State& s)
{
    CUdeviceptr all=0;unsigned char* waitForBoth=nullptr;
    void* skinArgs[]={&s.nodes,&s.maps,&s.positions,&all,&s.vertexCount};
    void* speculateArgs[]={&s.nodes,&s.maps,&s.motion,&all,&s.vertexCount,&s.speculativeDt,&s.speculativeGravity,&s.forces,&s.springs,&s.springCount};
    void* refitArgs[]={&s.positions,&s.triangles,&s.tree,&s.leaves,&s.boxes,&s.ready,&s.triangleCount,&s.motion,&waitForBoth};
    if(!s.launch(s.skin,s.vertexCount,skinArgs)||!s.launch(s.speculate,s.vertexCount,speculateArgs)||
       !s.check(cuMemsetD32Async(s.ready,0,s.treeCount,s.stream))||!s.launch(s.refit,s.triangleCount,refitArgs)||!s.invalidateSearch()) return 0;
    s.frozenStale=false;return 1;
}
// Outside graph capture: the partition changes launch sizes, and the refresh runs only when frozen parts moved.
bool prepareSurface(State& s)
{
    if(!s.vertexCount) return 1;
    return (!s.partitionStale||partitionSurface(s))&&(!s.frozenStale||refreshSurface(s));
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
    if(!s.forgetSides()) return 0;
    if(!s.invalidateSearch()) return 0;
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
    if(!s.forgetSides()) return 0;
    if(!s.invalidateSearch()) return 0;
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
// The kernels take cross(b-a,c-a) as a face's outward normal, but CAD obstacles can come wound inside out. Beside such a sheet
// a point reads as inside it, so contacts push it in and then hold it there. Closed obstacle shells enclosing a negative volume
// are turned around; soft surfaces come from tetrahedra and are left as they are.
std::pair<int,int> orientObstacleShells(const std::vector<gpu::btGpuXpbdVec>& points,const gpu::btGpuXpbdSurfaceVertex* vertices,
    std::vector<gpu::btGpuXpbdSurfaceTriangle>& triangles)
{
    // Static triangles arrive unindexed, so corners weld by body and exact position.
    struct Key { int body;unsigned x,y,z;bool operator==(const Key&) const=default; };
    struct Hash { size_t operator()(const Key& k) const { return std::hash<unsigned long long>{}((static_cast<unsigned long long>(k.x)*0x9E3779B97F4A7C15ull)^(k.y*0xC2B2AE3D27D4EB4Full)^(k.z*0x165667B19E3779F9ull)^unsigned(k.body)); } };
    std::unordered_map<Key,int,Hash> weld;std::vector<int> corner(triangles.size()*3,-1),parent;
    const auto bits=[](float f){unsigned u;std::memcpy(&u,&f,sizeof(u));return u;};
    const auto find=[&](int x){while(parent[size_t(x)]!=x) x=parent[size_t(x)]=parent[size_t(parent[size_t(x)])];return x;};
    for(size_t t=0;t<triangles.size();++t)
    {
        bool obstacle=true;for(int id:triangles[t].vertices) obstacle&=vertices[id].nodes[0]<0;
        if(!obstacle) continue;
        for(int j=0;j<3;++j)
        {
            const int id=triangles[t].vertices[j];const auto& p=points[size_t(id)];
            const auto [found,added]=weld.try_emplace(Key{vertices[id].body,bits(p.x),bits(p.y),bits(p.z)},int(parent.size()));
            if(added) parent.push_back(found->second);
            corner[t*3+size_t(j)]=found->second;
        }
        parent[size_t(find(corner[t*3+1]))]=find(corner[t*3]);parent[size_t(find(corner[t*3+2]))]=find(corner[t*3]);
    }
    std::unordered_map<unsigned long long,int> edges;
    const auto edge=[](int a,int b){return (static_cast<unsigned long long>(unsigned(a))<<32)|unsigned(b);};
    for(size_t t=0;t<triangles.size();++t) if(corner[t*3]>=0) for(int j=0;j<3;++j) ++edges[edge(corner[t*3+size_t(j)],corner[t*3+size_t(j+1)%3])];
    struct Shell { double volume=0;int edges=0,paired=0,repeated=0;gpu::btGpuXpbdVec reference{};bool referenced=false; };
    std::unordered_map<int,Shell> shells;
    for(size_t t=0;t<triangles.size();++t)
    {
        if(corner[t*3]<0) continue;
        auto& shell=shells[find(corner[t*3])];
        const auto& a=points[size_t(triangles[t].vertices[0])];const auto& b=points[size_t(triangles[t].vertices[1])];const auto& c=points[size_t(triangles[t].vertices[2])];
        if(!shell.referenced) { shell.reference=a;shell.referenced=true; }
        const auto& r=shell.reference;
        const double ax=a.x-r.x,ay=a.y-r.y,az=a.z-r.z,bx=b.x-r.x,by=b.y-r.y,bz=b.z-r.z,cx=c.x-r.x,cy=c.y-r.y,cz=c.z-r.z;
        shell.volume+=(ax*(by*cz-bz*cy)+ay*(bz*cx-bx*cz)+az*(bx*cy-by*cx))/6;
        for(int j=0;j<3;++j)
        {
            const int a0=corner[t*3+size_t(j)],b0=corner[t*3+size_t(j+1)%3];
            ++shell.edges;shell.paired+=edges.contains(edge(b0,a0));shell.repeated+=edges[edge(a0,b0)]>1;
        }
    }
    // Half the edges paired is enough, as CAD tessellations leave cracks along their seams. A shell wound both ways has no inside.
    const auto inverted=[](const Shell& shell){return shell.volume<0&&2*shell.paired>=shell.edges&&100*shell.repeated<=shell.edges;};
    int flippedShells=0,flippedTriangles=0;
    for(auto& [root,shell]:shells) flippedShells+=inverted(shell);
    for(size_t t=0;t<triangles.size();++t)
    {
        if(corner[t*3]<0) continue;
        const auto& shell=shells[find(corner[t*3])];
        if(inverted(shell)) { std::swap(triangles[t].vertices[1],triangles[t].vertices[2]);++flippedTriangles; }
    }
    return {flippedShells,flippedTriangles};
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
    std::vector<gpu::btGpuXpbdSurfaceTriangle> oriented(triangles,triangles+triangleCount);
    orientObstacleShells(points,vertices,oriented);
    triangles=oriented.data();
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
    if(s.sidedness||s.motionLimit)
    {
        CUdeviceptr legacy=0;size_t legacyBytes=0;const int legacySides=s.sidedness;
        if(!s.check(cuModuleGetGlobal(&legacy,&legacyBytes,s.module,"legacySides"))||!s.check(cuMemcpyHtoD(legacy,&legacySides,sizeof(int)))) { s.clearSurface();return 0; }
        static const int capKeepsVelocity=[]{const char* v=std::getenv("BT_GPU_XPBD_CAP_VELOCITY");return v&&std::string(v)=="1"?1:0;}();
        if(!s.check(cuModuleGetGlobal(&legacy,&legacyBytes,s.module,"capKeepsVelocity"))||!s.check(cuMemcpyHtoD(legacy,&capKeepsVelocity,sizeof(int)))) { s.clearSurface();return 0; }
        static const int projectByApproach=[]{const char* v=std::getenv("BT_GPU_XPBD_PROJECT_BLAME");return v&&std::string(v)=="0"?0:1;}();
        if(!s.check(cuModuleGetGlobal(&legacy,&legacyBytes,s.module,"projectByApproach"))||!s.check(cuMemcpyHtoD(legacy,&projectByApproach,sizeof(int)))) { s.clearSurface();return 0; }
        static const int cornerPlanes=[]{const char* v=std::getenv("BT_GPU_XPBD_CORNER_PLANES");return v?std::atoi(v):1;}(); // 2: also corners beside the face
        if(!s.check(cuModuleGetGlobal(&legacy,&legacyBytes,s.module,"cornerPlanes"))||!s.check(cuMemcpyHtoD(legacy,&cornerPlanes,sizeof(int)))) { s.clearSurface();return 0; }
        static const float freezeSlack=[]{const char* v=std::getenv("BT_GPU_XPBD_FREEZE_SLACK");return v?float(std::atof(v)):.005f;}(); // TEMPORARY SWITCH, scene units
        if(!s.check(cuModuleGetGlobal(&legacy,&legacyBytes,s.module,"freezeSlack"))||!s.check(cuMemcpyHtoD(legacy,&freezeSlack,sizeof(float)))) { s.clearSurface();return 0; }
        static const int evictLoosest=[]{const char* v=std::getenv("BT_GPU_XPBD_EVICT_PLANES");return v&&std::string(v)=="0"?0:1;}();
        static const int netExempt=[]{const char* v=std::getenv("BT_GPU_XPBD_NET_EXEMPT");return v&&std::string(v)=="0"?0:1;}();
        if(!s.check(cuModuleGetGlobal(&legacy,&legacyBytes,s.module,"netExempt"))||!s.check(cuMemcpyHtoD(legacy,&netExempt,sizeof(int)))) { s.clearSurface();return 0; }
        static const int velocityAdhesion=[]{const char* v=std::getenv("BT_GPU_XPBD_VELOCITY_ADHESION");return v&&std::string(v)=="1"?1:0;}();
        if(!s.check(cuModuleGetGlobal(&legacy,&legacyBytes,s.module,"velocityAdhesion"))||!s.check(cuMemcpyHtoD(legacy,&velocityAdhesion,sizeof(int)))) { s.clearSurface();return 0; }
        if(!s.check(cuModuleGetGlobal(&legacy,&legacyBytes,s.module,"evictLoosest"))||!s.check(cuMemcpyHtoD(legacy,&evictLoosest,sizeof(int)))) { s.clearSurface();return 0; }
        static const int pairPlanes=[]{const char* v=std::getenv("BT_GPU_XPBD_PAIR_PLANES");return v&&std::string(v)=="0"?0:1;}();
        if(!s.check(cuModuleGetGlobal(&legacy,&legacyBytes,s.module,"pairPlanes"))||!s.check(cuMemcpyHtoD(legacy,&pairPlanes,sizeof(int)))) { s.clearSurface();return 0; }
        // At most one side per contact; twice the contact capacity keeps the probe sequences short.
        s.sideCapacity=1;while(s.sideCapacity<2*s.contactCapacity) s.sideCapacity*=2;
        const int sideState[4]={0,0,0,0};
        if(!s.copy(s.previousPositions,points.data(),points.size()*sizeof(points[0]))||!s.copy(s.sideState,sideState,sizeof(sideState))||
           !s.check(cuMemAlloc(&s.sides,s.sideBytes()))||!s.check(cuMemAlloc(&s.sideUsed,s.sideUsedBytes()))||!s.check(cuMemsetD8(s.sides,0xff,s.sideBytes()))||
           !s.check(cuMemAlloc(&s.sidesBackup,s.sideBytes()))||!s.check(cuMemAlloc(&s.sideUsedBackup,s.sideUsedBytes()))||
           !s.check(cuMemAlloc(&s.sideStateBackup,4*sizeof(int)))||!s.check(cuMemAlloc(&s.previousBackup,points.size()*sizeof(points[0]))))
        { s.clearSurface();return 0; }
    }
    if(s.motionLimit)
    {
        const int stats[6]={0,0x3f800000,0,0,0,0};const int flag=s.motionLimit==1;
        if(!s.check(cuMemAlloc(&s.limitStart,size_t(s.count)*sizeof(gpu::btGpuXpbdNode)))||!s.check(cuMemAlloc(&s.limitFactors,size_t(s.count)*4))||
           !s.check(cuMemsetD32(s.limitFactors,0x3f800000,size_t(s.count)))||
           !s.check(cuMemAlloc(&s.limitNormals,size_t(s.count)*8))||!s.check(cuMemsetD32(s.limitNormals,0xffffffffu,size_t(s.count)*2))||!s.copy(s.limitStats,stats,sizeof(stats))||!s.copy(s.limitFlag,&flag,sizeof(flag))||
           !s.check(cuMemAlloc(&s.vertexSlots,size_t(vertexCount)*4))||!s.check(cuMemAlloc(&s.triangleSlots,size_t(std::max(triangleCount,1))*4))||
           !s.check(cuMemAlloc(&s.rigidFactors,size_t(std::max(s.rigidCount,1))*4))||
           !s.check(cuMemAlloc(&s.projectionSums,size_t(s.count)*sizeof(gpu::btGpuXpbdVec)))||!s.check(cuMemsetD8(s.projectionSums,0,size_t(s.count)*sizeof(gpu::btGpuXpbdVec)))||
           !s.check(cuMemAlloc(&s.projectionCounts,size_t(s.count)*4))||!s.check(cuMemsetD32(s.projectionCounts,0,size_t(s.count)))||
           !s.check(cuMemAlloc(&s.rigidProjectionSums,size_t(std::max(s.rigidCount,1))*sizeof(gpu::btGpuXpbdVec)))||
           !s.check(cuMemsetD8(s.rigidProjectionSums,0,size_t(std::max(s.rigidCount,1))*sizeof(gpu::btGpuXpbdVec)))||
           !s.check(cuMemAlloc(&s.rigidProjectionCounts,size_t(std::max(s.rigidCount,1))*4))||!s.check(cuMemsetD32(s.rigidProjectionCounts,0,size_t(std::max(s.rigidCount,1))))||!s.check(cuMemsetD32(s.rigidFactors,0x3f800000,size_t(std::max(s.rigidCount,1)))))
        { s.clearSurface();return 0; }
    }
    s.searchSkin=State::searchSkinMargins*margin;
    // Leaves, then their owners (kernels.cu listCandidates).
    if(s.searchSkin>0&&(!s.check(cuMemAlloc(&s.candidates,2*size_t(s.candidateCapacity)*sizeof(int)))||
       !s.check(cuMemAlloc(&s.searchState,8*sizeof(int)))||!s.check(cuMemsetD32(s.searchState,0,8))))
    { s.clearSurface();return 0; }
    s.notificationTriangleRanges=std::move(notificationTriangleRanges);
    s.vertexCount=vertexCount;s.triangleCount=triangleCount;s.treeCount=int(tree.size());s.margin=margin;s.clearance=clearance;return 1;
}
int surfacePositions(void* value,int count,gpu::btGpuXpbdVec* positions)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count!=s.vertexCount||!positions) { s.error="Surface download count mismatch";return 0; }
    return prepareSurface(s)&&updateSurface(s)&&s.check(cuMemcpyDtoH(positions,s.positions,count*sizeof(*positions)));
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
        // A frozen rigid that gains mass or velocity moves with the solver again; one posed from outside needs new boxes.
        for(size_t i=0;i<s.frozen.size()&&!s.partitionStale;++i) if(s.frozen[i])
        {
            const auto& a=bodies[i];auto& b=s.frozenStates[i];
            if(!stillRigid(a)) s.partitionStale=true;
            else if(!sameVector(a.position,b.position)||!sameVector(a.positionResidual,b.positionResidual)||
                    !std::equal(a.orientation,a.orientation+4,b.orientation)) {s.frozenStale=true;b=a;}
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
    s.rigids=next;s.acceptedRigids=accepted;s.rigidCount=count;s.attachments=0;s.attachmentBatches.clear();s.clearAttachmentSchedule();s.clearRigidGroups();s.clearSplitAttachments();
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
    // Coloring serializes attachments sharing a node; those between soft points are solved in parallel instead.
    std::vector<char> split(count,0);std::vector<int> splitReferences(s.count,0),splitNodes;
    std::vector<gpu::btGpuXpbdAttachment> splitAttachments;
    for(int i=0;i<count;++i)
    {
        if(grouped[i]||input[i].a.rigid>=0||input[i].b.rigid>=0) continue;
        split[i]=1;splitAttachments.push_back(input[i]);
        for(int entity:entitiesOf[i]) if(splitReferences[entity]++==0) splitNodes.push_back(entity);
    }
    std::vector<std::vector<int>> colors,entityColors(size_t(s.count)+s.rigidCount);
    for(int i=0;i<count;++i)
    {
        if(grouped[i]||split[i]) continue;
        const auto& entities=entitiesOf[i];
        std::vector<bool> used(colors.size(),false);for(int entity:entities) for(int c:entityColors[entity]) used[c]=true;
        int c=0;while(c<int(used.size())&&used[c]) ++c;if(c==int(colors.size())) colors.emplace_back();
        colors[c].push_back(i);for(int entity:entities) entityColors[entity].push_back(c);
    }
    std::vector<gpu::btGpuXpbdAttachment> ordered;std::vector<int> batches{0};
    for(const auto& color:colors) {for(int i:color) ordered.push_back(input[i]);batches.push_back(int(ordered.size()));}
    // Captured kernels retain pointers and batch bounds; values can change in place.
    if(batches==s.attachmentBatches&&groups==s.rigidGroupsHost&&splitReferences==s.splitReferencesHost&&int(splitAttachments.size())==s.splitAttachmentCount)
        return (ordered.empty()||s.check(cuMemcpyHtoD(s.attachments,ordered.data(),ordered.size()*sizeof(ordered[0]))))&&
            (groupAnchors.empty()||s.check(cuMemcpyHtoD(s.rigidGroupAnchors,groupAnchors.data(),groupAnchors.size()*sizeof(groupAnchors[0]))))&&
            (splitAttachments.empty()||s.check(cuMemcpyHtoD(s.splitAttachments,splitAttachments.data(),splitAttachments.size()*sizeof(splitAttachments[0]))));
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
    CUdeviceptr nextSplit=0,nextReferences=0,nextSplitNodes=0,nextDeltas=0;
    const std::vector<gpu::btGpuXpbdVec> zeroDeltas(splitNodes.empty()?0:size_t(s.count),gpu::btGpuXpbdVec{0,0,0});
    if(!s.copy(nextSplit,splitAttachments.data(),splitAttachments.size()*sizeof(splitAttachments[0]))||
       !s.copy(nextReferences,splitReferences.data(),splitNodes.empty()?0:splitReferences.size()*sizeof(int))||
       !s.copy(nextSplitNodes,splitNodes.data(),splitNodes.size()*sizeof(int))||
       !s.copy(nextDeltas,zeroDeltas.data(),zeroDeltas.size()*sizeof(zeroDeltas[0])))
        {for(auto p:{next,nextGroupAnchors,nextGroups,scheduleBuffer,nextSplit,nextReferences,nextSplitNodes,nextDeltas}) if(p) cuMemFree(p);return 0;}
    s.clearSplitAttachments();
    s.splitAttachments=nextSplit;s.splitReferences=nextReferences;s.splitNodes=nextSplitNodes;s.splitDeltas=nextDeltas;
    s.splitAttachmentCount=int(splitAttachments.size());s.splitNodeCount=int(splitNodes.size());s.splitReferencesHost=std::move(splitReferences);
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
    if(!s.forgetSides()) return 0;
    if(!s.invalidateSearch()) return 0;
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
// listed: may reuse the candidate lists, which hold every leaf in reach until a swept point moved half the skin.
bool discoverSurfaceContacts(State& s,bool listed=false)
{
    if(!s.vertexCount) return true;
            if(!updateSurface(s)||!s.check(cuMemsetD32Async(s.contactCount,0,1,s.stream))) return 0;
            State::LimitArgs limit=s.limitArgs();
            if(s.motionLimit)
            {
                void* clearArgs[]={&limit,&s.movingVertexCount,&s.movingLeafCount};
                if(!s.check(cuMemcpyDtoDAsync(s.limitStart,s.nodes,size_t(s.count)*sizeof(gpu::btGpuXpbdNode),s.stream))||
                   !s.launch(s.clearPlanes,std::max(s.movingVertexCount,s.movingLeafCount),clearArgs)) return 0;
            }
            void* speculateArgs[]={&s.nodes,&s.maps,&s.motion,&s.movingVertices,&s.movingVertexCount,&s.speculativeDt,&s.speculativeGravity,&s.forces,&s.springs,&s.springCount};
            if(!s.launch(s.speculate,s.movingVertexCount,speculateArgs)) return 0;
            listed=listed&&s.searchState;
            CUdeviceptr vertexRanges=listed?s.vertexRanges:0,triangleRanges=listed?s.triangleRanges:0;
            if(listed)
            {
                void* shiftArgs[]={&s.positions,&s.motion,&s.movingVertices,&s.movingVertexCount,&s.searchBuilt,&s.searchState};
                void* decideArgs[]={&s.searchState,&s.searchSkin};
                if(!s.launch(s.measureShift,s.movingVertexCount,shiftArgs)||!s.launch(s.decideSearch,1,decideArgs)||
                   !s.launch(s.recordSearch,s.movingVertexCount,shiftArgs)) return 0;
            }
            void* refitArgs[]={&s.positions,&s.triangles,&s.tree,&s.movingLeaves,&s.boxes,&s.ready,&s.movingLeafCount,&s.motion,&s.movingChildren};
            if(!s.launch(s.refit,s.movingLeafCount,refitArgs)) return 0;
            void* contactArgs[]={&s.nodes,&s.maps,&s.positions,&s.triangles,&s.tree,&s.boxes,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.queriedVertexCount,&s.margin,&s.failure,&s.incident,&s.disabledPairs,&s.disabledPairCount,&s.selfBodies,&s.selfBodyCount,&s.bodyFilters,&s.bodyFilterCount,&s.motion,&s.queriedVertices,&vertexRanges,&s.previousPositions,&s.sides,&s.sideUsed,&s.sideState,&s.sideCapacity,&limit};
            void* triangleArgs[]={&s.nodes,&s.maps,&s.positions,&s.triangles,&s.tree,&s.boxes,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.movingLeafCount,&s.margin,&s.failure,&s.disabledPairs,&s.disabledPairCount,&s.selfBodies,&s.selfBodyCount,&s.bodyFilters,&s.bodyFilterCount,&s.motion,&s.movingTriangles,&triangleRanges,&s.previousPositions,&s.sides,&s.sideUsed,&s.sideState,&s.sideCapacity,&limit};
            void* listVertexArgs[]={&s.maps,&s.positions,&s.triangles,&s.tree,&s.boxes,&s.queriedVertexCount,&s.margin,&s.failure,&s.disabledPairs,&s.disabledPairCount,&s.selfBodies,&s.selfBodyCount,&s.bodyFilters,&s.bodyFilterCount,&s.motion,&s.queriedVertices,
                &s.vertexRanges,&s.candidates,&s.candidateCapacity,&s.searchState,&s.searchSkin};
            void* testVertexArgs[]={&s.nodes,&s.maps,&s.positions,&s.triangles,&s.tree,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.queriedVertexCount,&s.margin,&s.failure,&s.incident,&s.motion,&s.queriedVertices,&s.vertexRanges,&s.candidates,&s.previousPositions,&s.sides,&s.sideUsed,&s.sideState,&s.sideCapacity,&limit};
            void* listTriangleArgs[]={&s.maps,&s.positions,&s.triangles,&s.tree,&s.boxes,&s.movingLeafCount,&s.margin,&s.failure,&s.disabledPairs,&s.disabledPairCount,&s.selfBodies,&s.selfBodyCount,&s.bodyFilters,&s.bodyFilterCount,&s.motion,&s.movingTriangles,
                &s.triangleRanges,&s.candidates,&s.candidateCapacity,&s.searchState,&s.searchSkin};
            void* testTriangleArgs[]={&s.nodes,&s.maps,&s.positions,&s.triangles,&s.tree,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.movingLeafCount,&s.margin,&s.failure,&s.motion,&s.movingTriangles,&s.triangleRanges,&s.candidates,&s.previousPositions,&s.sides,&s.sideUsed,&s.sideState,&s.sideCapacity,&limit};
            if(s.sides)
            {
                void* clearArgs[]={&s.sides,&s.sideUsed,&s.sideState,&s.sideCapacity};void* stateArgs[]={&s.sideState};
                if(!s.launch(s.clearSides,16384,clearArgs)||!s.launch(s.startSides,1,stateArgs)) return 0;
            }
            // Lists are built before the tree search, which then knows which queries overflowed.
            if(listed&&!s.launch(s.listVertexCandidates,s.queriedVertexCount,listVertexArgs)) return 0;
            if(!s.launch(s.discoverContacts,s.queriedVertexCount,contactArgs)||(listed&&!s.launch(s.testVertexCandidates,s.queriedVertexCount,testVertexArgs))) return 0;
            if(listed&&!s.launch(s.listTriangleCandidates,s.movingLeafCount,listTriangleArgs)) return 0;
            if(!s.launch(s.discoverTriangleContacts,s.movingLeafCount,triangleArgs)||(listed&&!s.launch(s.testTriangleCandidates,s.movingLeafCount,testTriangleArgs))) return 0;
            if(listed&&s.motionLimit)
            {
                void* planeArgs[]={&s.nodes,&s.maps,&s.positions,&s.triangles,&s.tree,&s.motion,&s.movingTriangles,&s.candidates,&s.candidateCapacity,&s.searchState,
                    &s.previousPositions,&s.sides,&s.sideState,&s.sideCapacity,&limit};
                if(!s.launch(s.triangleCandidatePlanes,65536,planeArgs)) return 0;
            }
            void* volumeArgs[]={&s.maps,&s.positions,&s.triangles,&s.tree,&s.boxes,&s.incident,&s.volumeBodies,&s.volumeCount,&s.volumeVertexCount,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.margin,&s.failure,&s.disabledPairs,&s.disabledPairCount,&s.selfBodies,&s.selfBodyCount,&s.bodyFilters,&s.bodyFilterCount,&s.volumeVertices};
            if(!s.launch(s.discoverVolumeContacts,s.volumeVertexCount*s.volumeCount,volumeArgs)) return 0;
            void* refineArgs[]={&s.nodes,&s.maps,&s.positions,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.margin,&s.failure,&s.motion};
            if(!s.check(cuLaunchKernel(s.refineTriangleContacts,1024,1,1,32,4,1,0,s.stream,refineArgs,nullptr))) return 0;
            void* completeArgs[]={&s.positions,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.margin,&s.failure,&s.motion};
            if(!s.launch(s.completeTriangleContacts,16384,completeArgs)) return 0;
            int tetCount=s.batches.back();
            void* prepArgs[]={&s.nodes,&s.tets,&s.tetBodies,&tetCount,&s.remapOffsets,&s.remapTets,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.friction,&s.frictionCount};
            if(!s.launch(s.prepareContacts,16384,prepArgs)) return 0;
            if(s.sides)
            {
                void* stateArgs[]={&s.sideState};
                if(!s.launch(s.swapSides,1,stateArgs)||
                   !s.check(cuMemcpyDtoDAsync(s.previousPositions,s.positions,size_t(s.vertexCount)*sizeof(gpu::btGpuXpbdVec),s.stream))) return 0;
            }
    return true;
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
    for(int k=0;k<config->substeps*config->iterations;++k)
    {
        float forceDt=dt;
        if(k%config->iterations==0 && !s.check(cuMemsetD32Async(s.accumulated,0,s.count*sizeof(gpu::btGpuXpbdVec)/sizeof(unsigned),s.stream))) return 0;
        if(s.rigidCount&&k%config->iterations==0&&!s.check(cuMemcpyDtoDAsync(s.startRigids,s.rigids,size_t(s.rigidCount)*sizeof(gpu::btGpuXpbdRigid),s.stream))) return 0;
        // PhysX TGS prepares contacts before integrating the first increment.
        if(s.vertexCount&&k>0&&k%config->iterations==0)
        {
            if(!discoverSurfaceContacts(s,true)) return false;
        }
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
        // TEMPORARY SWITCH: damping once per substep, as its iterations would in a row.
        static const bool dampPerSubstep=std::getenv("BT_GPU_XPBD_DAMP_PER_SUBSTEP")!=nullptr;
        int dampRepeats=dampPerSubstep?config->iterations:1;
        if(s.hasMaterialDamping&&(!dampPerSubstep||k%config->iterations==0))
        {
            if(fast&&!s.launch(s.initializeCopies,s.count*s.copyLanes,copyArgs)) return 0;
            for(size_t c=1;c<batches.size();++c)
            {
                int begin=batches[c-1],count=batches[c]-begin;
                void* args[]={&materialNodes,&materialTets,&begin,&count,&dt,&dampRepeats};
                if(!s.launch(fast?s.dampFast:s.damp,count,args)) return 0;
            }
            if(fast&&!s.launch(s.averageCopies,s.count,averageArgs)) return 0;
        }
        void* predictArgs[]={&s.nodes,&s.forces,&s.accumulated,&s.count,&dt,&gravity,&forceDt,&s.springs,&s.springCount};
        if(!s.launch(s.predict,s.count,predictArgs)) return 0;
        void* rigidArgs[]={&s.rigids,&s.rigidCount,&dt,&gravity};
        if(!s.launch(s.predictRigids,s.rigidCount,rigidArgs)) return 0;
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
        if(s.vertexCount)
        {
            if(!s.check(cuMemsetD32Async(s.corrections,0,s.count*sizeof(gpu::btGpuXpbdVec)/sizeof(unsigned),s.stream))||!s.check(cuMemsetD32Async(s.references,0,s.count,s.stream))) return 0;
            if(!resetRigidCorrections(s)) return 0;
            int velocityOnly=0;
            void* countArgs[]={&s.nodes,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.references,&s.clearance,&velocityOnly,&dt};
            if(!s.launch(s.countContacts,16384,countArgs)) return 0;
            void* solveArgs[]={&s.nodes,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.references,&s.corrections,&s.clearance,&velocityOnly,&dt};
            if(!s.launch(s.solveContacts,16384,solveArgs)) return 0;
            void* applyArgs[]={&s.nodes,&s.corrections,&s.accumulated,&s.count,&dt};
            if(!s.launch(s.applyContacts,s.count,applyArgs)) return 0;
            void* rigidApply[]={&s.rigids,&s.rigidCount,&dt,&velocityOnly};
            if(!s.launch(s.applyRigidContacts,s.rigidCount,rigidApply)) return 0;
        }
        // Split attachments enclose the colored sweeps, keeping their symmetric order.
        void* splitArgs[]={&s.nodes,&s.splitAttachments,&s.splitReferences,&s.splitDeltas,&s.splitAttachmentCount,&dt};
        void* splitApplyArgs[]={&s.nodes,&s.accumulated,&s.splitNodes,&s.splitReferences,&s.splitDeltas,&s.splitNodeCount,&dt};
        const auto solveSplit=[&]
        { return s.launch(s.solveSplitAttachments,s.splitAttachmentCount,splitArgs)&&s.launch(s.applySplitAttachments,s.splitNodeCount,splitApplyArgs); };
        if(!solveSplit()) return 0;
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
        if(!solveSplit()) return 0;
        for(size_t c=1;c<s.jointBatches.size();++c)
        {
            int begin=s.jointBatches[c-1],count=s.jointBatches[c]-begin;
            void* args[]={&s.rigids,&s.joints,&begin,&count,&dt};
            if(!s.launch(s.solveJoints,count,args)) return 0;
        }
        // The bound matters at the next search only, so the substep's last iteration clips.
        if(s.motionLimit&&s.vertexCount&&(k+1)%config->iterations==0)
        {
            State::LimitArgs limit=s.limitArgs();
            CUdeviceptr noNormals=0;
            void* vertexArgs[]={&s.nodes,&s.limitStart,&s.maps,&s.motion,&s.movingVertices,&s.movingVertexCount,&limit,&s.limitFactors,&noNormals};
            void* triangleArgs[]={&s.nodes,&s.limitStart,&s.maps,&s.triangles,&s.movingTriangles,&s.movingLeafCount,&limit,&s.limitFactors,&noNormals};
            void* vertexNormalArgs[]={&s.nodes,&s.limitStart,&s.maps,&s.motion,&s.movingVertices,&s.movingVertexCount,&limit,&s.limitFactors,&s.limitNormals};
            void* triangleNormalArgs[]={&s.nodes,&s.limitStart,&s.maps,&s.triangles,&s.movingTriangles,&s.movingLeafCount,&limit,&s.limitFactors,&s.limitNormals};
            void* applyNormalArgs[]={&s.nodes,&s.limitStart,&s.limitNormals,&limit,&s.accumulated,&s.count,&dt,&s.limitStats};
            // With the iteration's dt, the approach toward a clipped plane is taken back in full.
            void* applyArgs[]={&s.nodes,&s.limitStart,&s.limitFactors,&s.accumulated,&s.count,&dt,&s.limitStats};
            void* rigidArgs[]={&s.rigids,&s.rigidFactors,&s.rigidCount,&dt,&s.limitStats};
            // Projection along the planes keeps the motion along them; the factors after it only catch what is left.
            // TEMPORARY SWITCH: BT_GPU_XPBD_SEPARATE_CAPS=0 projects the caps together with the obstacle planes.
            static const bool separateCaps=[]{const char* v=std::getenv("BT_GPU_XPBD_SEPARATE_CAPS");return !v||std::string(v)!="0";}();
            int planeParts=separateCaps?1:3,capParts=2;
            void* projectVertexArgs[]={&s.nodes,&s.limitStart,&s.maps,&s.motion,&s.movingVertices,&s.movingVertexCount,&limit,&s.projectionSums,&s.projectionCounts,
                &s.rigidProjectionSums,&s.rigidProjectionCounts,&planeParts};
            void* projectCapArgs[]={&s.nodes,&s.limitStart,&s.maps,&s.motion,&s.movingVertices,&s.movingVertexCount,&limit,&s.projectionSums,&s.projectionCounts,
                &s.rigidProjectionSums,&s.rigidProjectionCounts,&capParts};
            void* projectTriangleArgs[]={&s.nodes,&s.limitStart,&s.maps,&s.triangles,&s.movingTriangles,&s.movingLeafCount,&limit,&s.projectionSums,&s.projectionCounts,
                &s.rigidProjectionSums,&s.rigidProjectionCounts};
            void* projectionArgs[]={&s.nodes,&s.projectionSums,&s.projectionCounts,&s.accumulated,&s.count,&dt,&s.limitStats};
            void* rigidProjectionArgs[]={&s.rigids,&s.rigidProjectionSums,&s.rigidProjectionCounts,&s.rigidCount,&dt};
            for(int pass=0;pass<State::projectionPasses;++pass)
                if(!s.launch(s.projectVertexMotion,s.movingVertexCount,projectVertexArgs)||!s.launch(s.projectTriangleMotion,s.movingLeafCount,projectTriangleArgs)||
                   !s.launch(s.applyProjection,s.count,projectionArgs)||!s.launch(s.applyRigidProjection,s.rigidCount,rigidProjectionArgs)) return 0;
            if(separateCaps&&(!s.launch(s.projectVertexMotion,s.movingVertexCount,projectCapArgs)||!s.launch(s.applyProjection,s.count,projectionArgs)||
                !s.launch(s.applyRigidProjection,s.rigidCount,rigidProjectionArgs))) return 0;
            for(int pass=0;State::normalClip&&pass<State::normalPasses;++pass)
                if(!s.launch(s.limitVertexMotion,s.movingVertexCount,vertexNormalArgs)||
                   !s.launch(s.limitTriangleMotion,s.movingLeafCount,triangleNormalArgs)||!s.launch(s.applyNormalLimit,s.count,applyNormalArgs)) return 0;
            if(!s.launch(s.limitVertexMotion,s.movingVertexCount,vertexArgs)||!s.launch(s.limitTriangleMotion,s.movingLeafCount,triangleArgs)||
               !s.launch(s.applyMotionLimit,s.count,applyArgs)||!s.launch(s.applyRigidLimit,s.rigidCount,rigidArgs)) return 0;
        }
        if((k+1)%config->iterations==0)
        {
            for(int v=0;v<config->velocityIterations && s.vertexCount;++v)
            {
                if(!s.check(cuMemsetD32Async(s.corrections,0,s.count*sizeof(gpu::btGpuXpbdVec)/sizeof(unsigned),s.stream))||!s.check(cuMemsetD32Async(s.references,0,s.count,s.stream))) return 0;
                if(!resetRigidCorrections(s)) return 0;
                int velocityOnly=1;
                void* countArgs[]={&s.nodes,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.references,&s.clearance,&velocityOnly,&dt};
                void* solveArgs[]={&s.nodes,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity,&s.references,&s.corrections,&s.clearance,&velocityOnly,&dt};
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
// Deepest penetration of any surface contact after a step, from a fresh search.
bool measurePenetration(State& s,float& deepest)
{
    CUfunction measure=nullptr;CUdeviceptr stats=0;size_t bytes=0;int values[8]={};
    if(!s.check(cuModuleGetFunction(&measure,s.module,"measurePenetration"))||!s.check(cuModuleGetGlobal(&stats,&bytes,s.module,"penetrationStats"))||
       !s.check(cuMemsetD32Async(stats,0,8,s.stream))||
       !s.check(cuMemsetD32Async(s.accumulated,0,s.count*sizeof(gpu::btGpuXpbdVec)/sizeof(unsigned),s.stream))||!discoverSurfaceContacts(s,true)) return false;
    void* args[]={&s.nodes,&s.accumulated,&s.maps,&s.triangles,&s.contactCache,&s.contactCount,&s.contactCapacity};
    if(!s.launch(measure,16384,args)||!s.check(cuStreamSynchronize(s.stream))||!s.check(cuMemcpyDtoH(values,stats,sizeof(values)))) return false;
    std::memcpy(&deepest,values+2,sizeof(float));
    return true;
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
    // Captured by value in each graph, which is keyed by dt, substeps and gravity.
    const float speculativeDt=float(config->dt/config->substeps);
    // Queried contacts were swept for the previous substep length; a longer substep needs a new search.
    if(speculativeDt>s.speculativeDt) s.contactsReady=false;
    s.speculativeDt=speculativeDt;
    s.speculativeGravity=config->gravity;
    if(!prepareSurface(s)) return 0;
    auto cached=std::find_if(s.graphs.begin(),s.graphs.end(),[&](const State::Graph& g){return sameStep(*config,g.config);});
    if(cached==s.graphs.end())
    {
        struct GraphProgress
        {
            void* user;
            void (*callback)(void*,int);
            ~GraphProgress() { if(callback) callback(user,100); }
        } progress{s.graphProgressUser,s.graphProgressCallback};
        if(progress.callback) progress.callback(progress.user,50);
        if(s.graphs.size()>=State::maxGraphs) { State::destroyGraph(s.graphs.front());s.graphs.erase(s.graphs.begin()); }
        State::Graph graph;graph.config=*config;
        if(!s.check(cuStreamBeginCapture(s.stream,CU_STREAM_CAPTURE_MODE_THREAD_LOCAL))) return 0;
        bool captured=enqueueStep(s,config);
        CUresult end=cuStreamEndCapture(s.stream,&graph.graph);
        if(!captured || !s.check(end) || !s.check(cuGraphInstantiateWithFlags(&graph.exec,graph.graph,0))) { State::destroyGraph(graph);return 0; }
        s.graphs.push_back(graph);cached=s.graphs.end()-1;
    }
    else if(cached!=s.graphs.end()-1)
    {
        // Keep the most recently used graph last, so eviction drops the least recently used one.
        std::rotate(cached,cached+1,s.graphs.end());cached=s.graphs.end()-1;
    }
    const CUgraphExec graphExec=cached->exec;
    // Preserve the last accepted state on numerical or contact-capacity rejection.
    const size_t rigidBytes=size_t(s.rigidCount)*sizeof(gpu::btGpuXpbdRigid);
    if(rigidBytes&&!s.check(cuMemcpyDtoDAsync(s.acceptedRigids,s.rigids,rigidBytes,s.stream))) return 0;
    const size_t nodeBytes=size_t(s.count)*sizeof(gpu::btGpuXpbdNode);
    const size_t rotationBytes=size_t(s.batches.back())*4*sizeof(float);
    if(config->materialMode==1 && rotationBytes && !s.check(cuMemcpyDtoDAsync(s.acceptedRotations,s.rotations,rotationBytes,s.stream))) return 0;
    if(!s.check(cuMemcpyDtoDAsync(s.acceptedNodes,s.nodes,nodeBytes,s.stream))) return 0;
    if(config->penetrationTolerance>0&&!s.backupSides()) return 0;
    float deepest=0;
    const float tolerance=std::fabs(config->penetrationTolerance);
    const bool measure=config->penetrationTolerance!=0&&s.vertexCount;
    // The backup motion limit repeats a rejected step once with the limit on, at the same substeps.
    for(int attempt=0;;++attempt)
    {
    const bool limited=s.motionLimit==1||(s.motionLimit==2&&attempt>0);
    if(s.limitFlag)
    {
        const int stats[6]={0,0x3f800000,0,0,0,0};
        if(!s.setLimit(limited)||!s.check(cuMemcpyHtoDAsync(s.limitStats,stats,sizeof(stats),s.stream))) return 0;
    }
    float fullDt=config->dt;
    void* startArgs[]={&s.nodes,&s.targets,&s.driveStart,&s.targetCount,&fullDt};
    const bool reuse=s.contactsReady&&!s.targetCount&&attempt==0;
    s.contactsReady=false;
    if(!s.launch(s.startDrive,s.targetCount,startArgs)||
       !s.check(cuMemsetD32Async(s.accumulated,0,s.count*sizeof(gpu::btGpuXpbdVec)/sizeof(unsigned),s.stream))) return 0;
    if(rigidBytes&&!s.check(cuMemcpyDtoDAsync(s.startRigids,s.rigids,rigidBytes,s.stream))) return 0;
    // First-substep discovery is shared with the callback query, independent of graph topology.
    if(!reuse&&!discoverSurfaceContacts(s,true)) return 0;
    if(!s.check(cuGraphLaunch(graphExec,s.stream)) || !s.check(cuStreamSynchronize(s.stream))) return 0;
    deepest=0;
    // The depth check sees the contacts' sides as the solver does.
    if(measure&&!measurePenetration(s,deepest)) return 0;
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
    int stats[6]={};float largest=0;
    if(s.limitFlag)
    {
        if(!s.check(cuMemcpyDtoH(stats,s.limitStats,sizeof(stats)))) return 0;
        std::memcpy(&largest,&stats[3],sizeof(largest));
    }
    // TEMPORARY SWITCH: BT_GPU_XPBD_CLIP_TOLERANCE (scene units), a clip this large means contacts lag behind the limit: the
    // step is repeated with more substeps as for penetration. Projections along planes do not count; they keep sliding.
    static const float clipTolerance=[]{const char* v=std::getenv("BT_GPU_XPBD_CLIP_TOLERANCE");return v?float(std::atof(v)):0.f;}();
    // TEMPORARY SWITCH: BT_GPU_XPBD_CAP_TOLERANCE (scene units), a cap clip this large held a node far off its predicted path
    // (e.g. a fast rotation at few substeps), which distorts its elements: the step is repeated with more substeps.
    static const float capTolerance=[]{const char* v=std::getenv("BT_GPU_XPBD_CAP_TOLERANCE");return v?float(std::atof(v)):0.f;}();
    float capClip=0;
    if(limited)
    {
        CUdeviceptr capPtr=0;size_t capBytes=0;
        if(cuModuleGetGlobal(&capPtr,&capBytes,s.module,"largestCapClip")==CUDA_SUCCESS&&cuMemcpyDtoH(&capClip,capPtr,sizeof(capClip))==CUDA_SUCCESS)
            cuMemsetD32(capPtr,0,1);
    }
    const bool clipped=limited&&((clipTolerance>0&&largest>clipTolerance)||(capTolerance>0&&capClip>capTolerance));
    const bool rejected=measure&&config->penetrationTolerance>0&&(deepest>std::max(tolerance,s.acceptedPenetration+.5f*tolerance)||clipped);
    if(rejected)
    {
        // Roll back; the caller repeats the step with more substeps.
        if(rigidBytes&&!s.check(cuMemcpyDtoDAsync(s.rigids,s.acceptedRigids,rigidBytes,s.stream))) return 0;
        if(config->materialMode==1 && rotationBytes && !s.check(cuMemcpyDtoDAsync(s.rotations,s.acceptedRotations,rotationBytes,s.stream))) return 0;
        if(!s.check(cuMemcpyDtoDAsync(s.nodes,s.acceptedNodes,nodeBytes,s.stream))||!s.invalidateSearch()||!s.restoreSides()||!s.check(cuStreamSynchronize(s.stream))) return 0;
        if(s.motionLimit==2&&attempt==0) continue;
        return 2;
    }
    break;
    }
    // Penetration over the tolerance is a reference only once a step that may not be repeated left it; from then on
    // a step may not leave it more than half the tolerance above the lowest it has been since.
    if(measure&&tolerance>0)
        s.acceptedPenetration=deepest<=tolerance?0.f:config->penetrationTolerance<0?deepest:std::min(s.acceptedPenetration>0?s.acceptedPenetration:deepest,deepest);
    if(s.impulseReporting && (!s.check(cuMemcpyDtoH(&s.lastImpulseCount,s.impulseCount,sizeof(int)))||
        !s.check(cuMemcpyDtoH(&s.lastImpulseOverflow,s.impulseOverflow,sizeof(int))))) return 0;
    return 1;
}
int download(void* value,int count,gpu::btGpuXpbdNode* nodes)
{
    auto& s=*static_cast<State*>(value);Current current(s);if(!current.valid) return 0;
    if(count!=s.count||!nodes) { s.error="Download count mismatch";return 0; }
    return s.check(cuMemcpyDtoH(nodes,s.nodes,count*sizeof(*nodes)));
}
int device(void* value) { return static_cast<State*>(value)->ordinal; }
const char* devices(void* value) { return value?static_cast<State*>(value)->devices.c_str():creationDevices.c_str(); }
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
       !prepareSurface(s)||!discoverSurfaceContacts(s,true)) return 0;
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
const gpu::btGpuXpbdTgsApi api={create,destroy,upload,forces,step,download,error,surface,surfacePositions,embed,targets,disabledPairs,updateNodes,friction,springs,rigids,downloadRigids,attachments,updateRigids,joints,selfCollision,contacts,downloadContacts,enableContactImpulses,contactImpulses,setGraphProgressCallback,bodyFilters,device,devices};
}
const gpu::btGpuXpbdTgsApi* gpuApi()
{
    return &api;
}
