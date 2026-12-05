SUBDIRS(pendulum )

INCLUDE_DIRECTORIES(
		"${PROJECT_SOURCE_DIR}/src"
		"${PROJECT_SOURCE_DIR}/test/gtest-1.7.0/include")

ADD_DEFINITIONS(-DUSE_GTEST)
ADD_DEFINITIONS(-D_VARIADIC_MAX=10)

LINK_LIBRARIES(BulletDynamics BulletCollision LinearMath gtest)

IF (NOT WIN32)
	FIND_PACKAGE(Threads)
	LINK_LIBRARIES( ${CMAKE_THREAD_LIBS_INIT} )
ENDIF()

ADD_EXECUTABLE(Test_btKinematicCharacterController test_btKinematicCharacterController.cpp)

ADD_TEST(Test_btKinematicCharacterController_PASS Test_btKinematicCharacterController)

ADD_EXECUTABLE(Test_btUnitMassConstraints test_btUnitMassConstraints.cpp)
SET_TARGET_PROPERTIES(Test_btUnitMassConstraints PROPERTIES CXX_STANDARD 11 CXX_STANDARD_REQUIRED ON)
ADD_TEST(Test_btUnitMassConstraints_PASS Test_btUnitMassConstraints)

IF (INTERNAL_ADD_POSTFIX_EXECUTABLE_NAMES)
			SET_TARGET_PROPERTIES(Test_btKinematicCharacterController PROPERTIES  DEBUG_POSTFIX "_Debug")
			SET_TARGET_PROPERTIES(Test_btKinematicCharacterController PROPERTIES  MINSIZEREL_POSTFIX "_MinsizeRel")
			SET_TARGET_PROPERTIES(Test_btKinematicCharacterController PROPERTIES  RELWITHDEBINFO_POSTFIX "_RelWithDebugInfo")
ENDIF(INTERNAL_ADD_POSTFIX_EXECUTABLE_NAMES)

ADD_EXECUTABLE(Test_btDeformableBlockPreconditioner test_btDeformableBlockPreconditioner.cpp)
SET_TARGET_PROPERTIES(Test_btDeformableBlockPreconditioner PROPERTIES CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON)
TARGET_LINK_LIBRARIES(Test_btDeformableBlockPreconditioner BulletSoftBody)
ADD_TEST(Test_btDeformableBlockPreconditioner_PASS Test_btDeformableBlockPreconditioner)

IF(WIN32)
    ADD_LIBRARY(XpbdWorldBridge SHARED xpbd_world_bridge.cpp)
    SET_TARGET_PROPERTIES(XpbdWorldBridge PROPERTIES CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON)
    TARGET_COMPILE_OPTIONS(XpbdWorldBridge PRIVATE "$<$<CXX_COMPILER_ID:MSVC>:/fp:precise>")
    TARGET_LINK_LIBRARIES(XpbdWorldBridge BulletSoftBody)
    ADD_EXECUTABLE(Test_btGpuXpbdWorld test_btGpuXpbdWorld.cpp)
    SET_TARGET_PROPERTIES(Test_btGpuXpbdWorld PROPERTIES CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON)
    TARGET_LINK_LIBRARIES(Test_btGpuXpbdWorld BulletSoftBody)
    IF(TARGET BulletGpuXpbdTgs)
        SET_TARGET_PROPERTIES(Test_btGpuXpbdWorld XpbdWorldBridge PROPERTIES
            RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin/$<CONFIG>")
        ADD_DEPENDENCIES(Test_btGpuXpbdWorld XpbdWorldBridge BulletGpuXpbdTgs)
        ADD_TEST(Test_btGpuXpbdWorld_PASS Test_btGpuXpbdWorld)
    ENDIF()
ENDIF()

ADD_EXECUTABLE(Test_btDeformableAnchor test_btDeformableAnchor.cpp)
SET_TARGET_PROPERTIES(Test_btDeformableAnchor PROPERTIES CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON)
TARGET_LINK_LIBRARIES(Test_btDeformableAnchor BulletSoftBody)
ADD_TEST(Test_btDeformableAnchor_PASS Test_btDeformableAnchor)

ADD_EXECUTABLE(Test_btDeformableShellForce test_btDeformableShellForce.cpp)
SET_TARGET_PROPERTIES(Test_btDeformableShellForce PROPERTIES CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON)
TARGET_LINK_LIBRARIES(Test_btDeformableShellForce BulletSoftBody)
ADD_TEST(Test_btDeformableShellForce_PASS Test_btDeformableShellForce)

ADD_EXECUTABLE(Test_btDeformableSoftLink test_btDeformableSoftLink.cpp)
SET_TARGET_PROPERTIES(Test_btDeformableSoftLink PROPERTIES CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON)
TARGET_LINK_LIBRARIES(Test_btDeformableSoftLink BulletSoftBody)
ADD_TEST(Test_btDeformableSoftLink_PASS Test_btDeformableSoftLink)
