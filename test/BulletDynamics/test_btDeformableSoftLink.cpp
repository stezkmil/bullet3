#include <gtest/gtest.h>
#include "BulletCollision/CollisionShapes/btBoxShape.h"
#include "BulletCollision/BroadphaseCollision/btDbvtBroadphase.h"
#include "BulletCollision/CollisionDispatch/btCollisionDispatcher.h"
#include "BulletSoftBody/btDeformableMultiBodyDynamicsWorld.h"
#include "BulletSoftBody/btDeformableMultiBodyConstraintSolver.h"
#include "BulletSoftBody/btDeformableBodySolver.h"
#include "BulletSoftBody/btDeformableLinearElasticityForce.h"
#include "BulletSoftBody/btDeformableGravityForce.h"
#include "BulletSoftBody/btDeformableNodalForce.h"
#include "BulletSoftBody/btSoftBodyRigidBodyCollisionConfiguration.h"
#include <cmath>
#include <memory>
#include <ostream>
#include <vector>

// CPU solver modes selectable in VRUT's Low quality.
struct SoftLinkMode
{
	const char* name;
	bool implicit, projection, lineSearch;
};
static std::ostream& operator<<(std::ostream& stream, const SoftLinkMode& mode) { return stream << mode.name; }

class DeformableSoftLink : public ::testing::TestWithParam<SoftLinkMode>
{
protected:
	btSoftBodyRigidBodyCollisionConfiguration configuration;
	btCollisionDispatcher dispatcher{&configuration};
	btDbvtBroadphase broadphase;
	btDeformableMultiBodyConstraintSolver constraints;
	btDeformableBodySolver solver;
	std::unique_ptr<btDeformableMultiBodyDynamicsWorld> world;
	std::vector<std::unique_ptr<btSoftBody>> bodies;
	std::vector<std::unique_ptr<btDeformableLagrangianForce>> forces;
	static constexpr btScalar dt = btScalar(0.002);

	void SetUp() override
	{
		world = std::make_unique<btDeformableMultiBodyDynamicsWorld>(&dispatcher, &broadphase, &constraints, &configuration, &solver);
		constraints.setDeformableSolver(&solver);
		world->setImplicit(GetParam().implicit);
		world->setUseProjection(GetParam().projection);
		world->setLineSearch(GetParam().lineSearch);
		solver.setMaxNewtonIterations(10);
		solver.setNewtonTolerance(1e-6);
		world->setGravity(btVector3(0, 0, 0));
		world->getSolverInfo().m_numIterations = 100;
		world->getSolverInfo().m_leastSquaresResidualThreshold = 1e-16;
	}

	void TearDown() override
	{
		for (auto& force : forces) world->removeForce(force.get());
		for (auto& body : bodies) world->removeSoftBody(body.get());
	}

	// Unit tetrahedron translated by offset, with one elastic material.
	btSoftBody& addTetra(const btVector3& offset, btScalar mass = 1)
	{
		const btVector3 positions[] = {offset, offset + btVector3(1, 0, 0), offset + btVector3(0, 1, 0), offset + btVector3(0, 0, 1)};
		const btScalar masses[] = {mass, mass, mass, mass};
		bodies.push_back(std::make_unique<btSoftBody>(&world->getWorldInfo(), 4, positions, masses));
		btSoftBody& body = *bodies.back();
		body.appendTetra(0, 1, 2, 3);
		body.initializeDmInverse();
		body.m_tetraScratches.resize(1);
		body.m_tetraScratchesTn.resize(1);
		body.m_cfg.collisions = 0;
		world->addSoftBody(&body, 1, 0);
		forces.push_back(std::make_unique<btDeformableLinearElasticityForce>(10000, 10000, 0, 1));
		world->addForce(&body, forces.back().get());
		return body;
	}

	btScalar worstResidual() const
	{
		btScalar worst = 0;
		for (const auto& link : world->getDeformableSoftLinks()) worst = btMax(worst, link.error().length());
		return worst;
	}

	btVector3 momentum() const
	{
		btVector3 result(0, 0, 0);
		for (const auto& body : bodies)
			for (int n = 0; n < body->m_nodes.size(); ++n)
				if (body->m_nodes[n].m_im > 0) result += body->m_nodes[n].m_v / body->m_nodes[n].m_im;
		return result;
	}

	static btScalar largestStrain(const btSoftBody& body, const btVector3* rest)
	{
		const int edges[][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
		btScalar strain = 0;
		for (const auto& e : edges)
			strain = btMax(strain, btFabs((body.m_nodes[e[1]].m_x - body.m_nodes[e[0]].m_x).length() / (rest[e[1]] - rest[e[0]]).length() - 1));
		return strain;
	}
};

// B sits 0.2 above A; node 3 of A pairs with B's node 0, the others with their counterparts (partly extrapolated embeddings).
static const std::vector<std::pair<int, int>> stackedPairs = {{0, 0}, {1, 1}, {2, 2}, {3, 0}};

TEST_P(DeformableSoftLink, PullOnOneBodyDragsTheOtherRigidlyAndConservesMomentum)
{
	btSoftBody& a = addTetra(btVector3(0, 0, 0));
	btSoftBody& b = addTetra(btVector3(0, 0, btScalar(1.2)));
	ASSERT_EQ(world->appendDeformableSoftLinks(&a, &b, stackedPairs, 7), 4);
	EXPECT_LT(worstResidual(), 1e-12);
	a.setActivationState(ISLAND_SLEEPING);
	btAlignedObjectArray<int> selected;
	for (int i = 0; i < 4; ++i) selected.push_back(i);
	auto pull = std::make_unique<btDeformableNodalForce>(&b, selected, btVector3(0, 4, 0));
	world->addForce(pull.get());
	for (int step = 0; step < 100; ++step)
	{
		world->stepSimulation(dt, 0);
		EXPECT_TRUE(a.isActive()) << "a linked body wakes with its partner";
		EXPECT_LT(worstResidual(), 1e-6) << "step " << step;
		EXPECT_LT((momentum() - btVector3(0, 4 * dt * (step + 1), 0)).length(), 2e-4) << "step " << step;
	}
	// The pull acts above the pair's centre of mass, so it also spins the pair; the unloaded half still carries a large share.
	btVector3 momentumA(0, 0, 0);
	for (int n = 0; n < 4; ++n) momentumA += a.m_nodes[n].m_v / a.m_nodes[n].m_im;
	EXPECT_GT(momentumA.y(), 0.2 * momentum().y()) << "the unloaded body is dragged along";
	world->removeForce(pull.get());
}

TEST_P(DeformableSoftLink, OffsetsRotateWithTheBodies)
{
	btSoftBody& a = addTetra(btVector3(0, 0, 0));
	btSoftBody& b = addTetra(btVector3(0, 0, btScalar(1.2)));
	ASSERT_EQ(world->appendDeformableSoftLinks(&a, &b, stackedPairs, 7), 4);
	btVector3 restA[4], restB[4];
	for (int n = 0; n < 4; ++n)
	{
		restA[n] = a.m_nodes[n].m_x;
		restB[n] = b.m_nodes[n].m_x;
	}
	const btVector3 centre(btScalar(0.25), btScalar(0.25), btScalar(1.1)), omega(0, 0, 2);
	for (auto* body : {&a, &b})
		for (int n = 0; n < 4; ++n) body->m_nodes[n].m_v = body->m_nodes[n].m_vn = omega.cross(body->m_nodes[n].m_x - centre);
	const auto frame = [](const btSoftBody& body)
	{
		const btVector3 u = (body.m_nodes[1].m_x - body.m_nodes[0].m_x).normalized();
		const btVector3 w = u.cross(body.m_nodes[2].m_x - body.m_nodes[0].m_x).normalized();
		const btVector3 v = w.cross(u);
		return btMatrix3x3(u.x(), v.x(), w.x(), u.y(), v.y(), w.y(), u.z(), v.z(), w.z());
	};
	const btMatrix3x3 initialFrame = frame(b);
	std::vector<btVector3> initial;
	for (const auto& link : world->getDeformableSoftLinks()) initial.push_back(a.m_nodes[link.nodeA].m_x - b.m_nodes[link.nodeB].m_x);
	for (int step = 0; step < 250; ++step) world->stepSimulation(dt, 0);
	const btMatrix3x3 rotation = frame(b) * initialFrame.transpose();
	EXPECT_GT(btAcos(btMin(btScalar(1), (rotation[0][0] + rotation[1][1] + rotation[2][2] - 1) / 2)), 0.5);
	for (size_t i = 0; i < initial.size(); ++i)
	{
		const auto& link = world->getDeformableSoftLinks()[i];
		EXPECT_LT((a.m_nodes[link.nodeA].m_x - b.m_nodes[link.nodeB].m_x - rotation * initial[i]).length(), 0.02);
	}
	// A world-fixed offset would distort both bodies by roughly the offset length.
	EXPECT_LT(largestStrain(a, restA), 0.01);
	EXPECT_LT(largestStrain(b, restB), 0.01);
	EXPECT_LT(worstResidual(), 1e-6);
}

// A body held by links to a frozen soft fixture must sag exactly like an identical body held by static rigid anchors.
TEST_P(DeformableSoftLink, HangsAsStiffAsRigidAnchors)
{
	// Projection mode cannot express coupled link rows; links are projected after its elasticity solve, as dynamic anchors are.
	if (GetParam().projection) return;
	const btVector3 apart(5, 0, 0);
	btSoftBody& anchored = addTetra(btVector3(0, 0, 0));
	btSoftBody& linked = addTetra(apart);
	btSoftBody& fixture = addTetra(apart);
	for (int n = 0; n < 4; ++n) fixture.m_nodes[n].m_frozen = 1;
	forces.push_back(std::make_unique<btDeformableGravityForce>(btVector3(0, 0, -10)));
	world->addForce(&anchored, forces.back().get());
	world->addForce(&linked, forces.back().get());
	btBoxShape shape(btVector3(1, 1, 1));
	btRigidBody fixedRigid(0, nullptr, &shape);
	world->addRigidBody(&fixedRigid, 1, 0);
	for (int n = 0; n < 3; ++n) anchored.appendDeformableAnchor(n, &fixedRigid, 0);
	ASSERT_EQ(world->appendDeformableSoftLinks(&linked, &fixture, {{0, 0}, {1, 1}, {2, 2}}, 3), 3);
	btVector3 rest[4];
	for (int n = 0; n < 4; ++n) rest[n] = linked.m_nodes[n].m_x;
	const btVector3 restAnchored = anchored.m_nodes[3].m_x;
	// Includes the step where both bodies fall asleep with velocity left over.
	for (int step = 0; step < 300; ++step) world->stepSimulation(dt, 0);
	const btVector3 sagAnchored = anchored.m_nodes[3].m_x - restAnchored, sagLinked = linked.m_nodes[3].m_x - rest[3];
	EXPECT_LT(sagAnchored.z(), -1e-4) << "gravity deforms the held body";
	EXPECT_LT((sagAnchored - sagLinked).length(), 1e-3 * sagAnchored.length());
	for (int n = 0; n < 3; ++n) EXPECT_LT((linked.m_nodes[n].m_x - rest[n]).length(), 1e-6) << "linked node " << n;
	for (int n = 0; n < 3; ++n) anchored.removeDeformableAnchor(n);
	world->removeRigidBody(&fixedRigid);
}

TEST_P(DeformableSoftLink, RemovalReleasesTheBodies)
{
	btSoftBody& a = addTetra(btVector3(0, 0, 0));
	btSoftBody& b = addTetra(btVector3(0, 0, btScalar(1.2)));
	ASSERT_EQ(world->appendDeformableSoftLinks(&a, &b, stackedPairs, 7), 4);
	for (int n = 0; n < 4; ++n) b.m_nodes[n].m_v = b.m_nodes[n].m_vn = btVector3(1, 0, 0);
	EXPECT_EQ(world->removeDeformableSoftLinksByUserIndex(7), 4);
	for (int step = 0; step < 10; ++step) world->stepSimulation(dt, 0);
	for (int n = 0; n < 4; ++n)
	{
		EXPECT_LT(a.m_nodes[n].m_v.length(), 1e-9) << "unlinked body stays at rest";
		EXPECT_NEAR(b.m_nodes[n].m_v.x(), 1, 1e-6);
	}
}

INSTANTIATE_TEST_CASE_P(CpuModes, DeformableSoftLink,
	::testing::Values(SoftLinkMode{"ExplicitLagrange", false, false, false}, SoftLinkMode{"ExplicitProjection", false, true, false},
		SoftLinkMode{"ImplicitLagrange", true, false, false}, SoftLinkMode{"ImplicitProjection", true, true, false},
		SoftLinkMode{"ImplicitLineSearch", true, false, true}));

int main(int argc, char** argv)
{
	::testing::InitGoogleTest(&argc, argv);
	return RUN_ALL_TESTS();
}
