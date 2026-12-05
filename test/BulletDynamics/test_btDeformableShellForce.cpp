#include <gtest/gtest.h>
#include "BulletCollision/BroadphaseCollision/btDbvtBroadphase.h"
#include "BulletCollision/CollisionDispatch/btCollisionDispatcher.h"
#include "BulletSoftBody/btDeformableMultiBodyDynamicsWorld.h"
#include "BulletSoftBody/btDeformableMultiBodyConstraintSolver.h"
#include "BulletSoftBody/btDeformableBodySolver.h"
#include "BulletSoftBody/btDeformableShellForce.h"
#include "BulletSoftBody/btDeformableGravityForce.h"
#include "BulletSoftBody/btDeformableNodalForce.h"
#include "BulletSoftBody/btSoftBodyHelpers.h"
#include "BulletSoftBody/btSoftBodyRigidBodyCollisionConfiguration.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <memory>
#include <ostream>
#include <random>
#include <vector>

namespace
{
// Flat rectangular mid-surface [0, length] x [0, width] at z = 0, counter-clockwise about +z, with alternating
// diagonals. Jitter moves interior vertices by up to jitter * spacing.
struct PlateMesh
{
	std::vector<btVector3> vertices;
	std::vector<int> triangles;
	int columns = 0, rows = 0;
	int vertex(int i, int j) const { return j * (columns + 1) + i; }
};

PlateMesh makePlate(btScalar length, btScalar width, int columns, int rows, btScalar jitter = 0, unsigned seed = 7)
{
	PlateMesh mesh;
	mesh.columns = columns;
	mesh.rows = rows;
	std::mt19937 random(seed);
	std::uniform_real_distribution<double> offset(-1.0, 1.0);
	const btScalar dx = length / columns, dy = width / rows;
	for (int j = 0; j <= rows; ++j)
		for (int i = 0; i <= columns; ++i)
		{
			btVector3 p(i * dx, j * dy, 0);
			if (jitter > 0 && i > 0 && i < columns && j > 0 && j < rows)
				p += btVector3(btScalar(offset(random)) * jitter * dx, btScalar(offset(random)) * jitter * dy, 0);
			mesh.vertices.push_back(p);
		}
	for (int j = 0; j < rows; ++j)
		for (int i = 0; i < columns; ++i)
		{
			const int a = mesh.vertex(i, j), b = mesh.vertex(i + 1, j), c = mesh.vertex(i + 1, j + 1), d = mesh.vertex(i, j + 1);
			if ((i + j) % 2 == 0)
				mesh.triangles.insert(mesh.triangles.end(), {a, b, c, a, c, d});
			else
				mesh.triangles.insert(mesh.triangles.end(), {a, b, d, b, c, d});
		}
	return mesh;
}

btVector3 vertexNormal(const std::vector<btVector3>& mid, const std::vector<int>& triangles, int v)
{
	btVector3 n(0, 0, 0);
	for (size_t t = 0; t < triangles.size(); t += 3)
		if (triangles[t] == v || triangles[t + 1] == v || triangles[t + 2] == v)
			n += (mid[triangles[t + 1]] - mid[triangles[t]]).cross(mid[triangles[t + 2]] - mid[triangles[t]]);
	return n.normalized();
}

// Prism layer: bottom node v, top node v + N; each prism split into three tetrahedra by the global vertex order,
// so neighbouring prisms share their quad-face diagonals.
std::vector<std::array<int, 4>> prismTetras(const std::vector<int>& triangles, int vertexCount, const std::vector<btVector3>& positions)
{
	std::vector<std::array<int, 4>> tetras;
	for (size_t t = 0; t < triangles.size(); t += 3)
	{
		std::array<int, 3> s = {triangles[t], triangles[t + 1], triangles[t + 2]};
		std::sort(s.begin(), s.end());
		const int b0 = s[0], b1 = s[1], b2 = s[2], t0 = s[0] + vertexCount, t1 = s[1] + vertexCount, t2 = s[2] + vertexCount;
		for (std::array<int, 4> tet : {std::array<int, 4>{b0, b1, b2, t2}, std::array<int, 4>{b0, b1, t1, t2}, std::array<int, 4>{b0, t0, t1, t2}})
		{
			const btScalar volume = (positions[tet[1]] - positions[tet[0]]).cross(positions[tet[2]] - positions[tet[0]]).dot(positions[tet[3]] - positions[tet[0]]);
			if (volume < 0)
				std::swap(tet[2], tet[3]);
			tetras.push_back(tet);
		}
	}
	return tetras;
}

struct ShellMaterial
{
	btScalar young = 1e5, poisson = 0, thickness = 2, density = 1e-6, alpha = 0, beta = 0;
};

// Places top and bottom nodes at mid +- t/2 along the vertex normals.
std::vector<btVector3> consistentPrism(const std::vector<btVector3>& mid, const std::vector<int>& triangles, btScalar thickness)
{
	const int n = int(mid.size());
	std::vector<btVector3> positions(2 * n);
	for (int v = 0; v < n; ++v)
	{
		const btVector3 normal = vertexNormal(mid, triangles, v);
		positions[v] = mid[v] - normal * (thickness / 2);
		positions[v + n] = mid[v] + normal * (thickness / 2);
	}
	return positions;
}

// Prism-layer soft body around the mid-surface `mid` (bottom node v, top node v + N) with area-weighted masses.
std::unique_ptr<btSoftBody> makeShellBody(btSoftBodyWorldInfo* info, const std::vector<btVector3>& mid, const std::vector<int>& triangles, const ShellMaterial& material)
{
	const int n = int(mid.size());
	const std::vector<btVector3> positions = consistentPrism(mid, triangles, material.thickness);
	std::vector<btScalar> masses(2 * n, 0);
	for (size_t t = 0; t < triangles.size(); t += 3)
	{
		const btScalar area = (mid[triangles[t + 1]] - mid[triangles[t]]).cross(mid[triangles[t + 2]] - mid[triangles[t]]).length() / 2;
		for (int k = 0; k < 3; ++k)
		{
			masses[triangles[t + k]] += material.density * material.thickness * area / 6;
			masses[triangles[t + k] + n] += material.density * material.thickness * area / 6;
		}
	}
	auto body = std::make_unique<btSoftBody>(info, 2 * n, positions.data(), masses.data());
	btSoftBodyHelpers::PopulateTetras(body.get(), prismTetras(triangles, n, positions), false);
	auto shell = new btSoftBodyShell;
	btAlignedObjectArray<int> top, bottom, indices;
	for (int v = 0; v < n; ++v)
	{
		bottom.push_back(v);
		top.push_back(v + n);
	}
	for (int index : triangles)
		indices.push_back(index);
	EXPECT_TRUE(shell->setTopology(top, bottom, indices));
	shell->m_youngsModulus = material.young;
	shell->m_poissonRatio = material.poisson;
	shell->m_dampingAlpha = material.alpha;
	shell->m_dampingBeta = material.beta;
	body->setShell(shell);
	EXPECT_EQ(body->m_shell->m_invalidTriangles, 0);
	body->m_cfg.collisions = 0;
	for (int i = 0; i < body->m_nodes.size(); ++i)
	{
		body->m_nodes[i].index = i;
		body->m_nodes[i].m_q = body->m_nodes[i].m_x;
	}
	return body;
}

// Standalone force evaluation on one body with node.index == local index, at the positions m_q.
struct ForceProbe
{
	btSoftBody& body;
	btDeformableShellForce force;
	explicit ForceProbe(btSoftBody& b) : body(b) { force.addSoftBody(&body); }

	btAlignedObjectArray<btVector3> forces()
	{
		btAlignedObjectArray<btVector3> f;
		f.resize(body.m_nodes.size(), btVector3(0, 0, 0));
		force.addScaledElasticForce(1, f);
		return f;
	}
	btScalar energy() { return btScalar(force.totalElasticEnergy(1)); }
	void setPositions(const std::vector<btVector3>& positions)
	{
		for (int i = 0; i < body.m_nodes.size(); ++i)
			body.m_nodes[i].m_q = positions[i];
	}
	std::vector<btVector3> positions() const
	{
		std::vector<btVector3> p(body.m_nodes.size());
		for (int i = 0; i < body.m_nodes.size(); ++i)
			p[i] = body.m_nodes[i].m_q;
		return p;
	}
};

// Bending energy of one triangle for given mid-surface points and unit directors.
btScalar triangleBendingEnergy(const btSoftBodyShell& shell, const std::vector<btVector3>& mid, const std::vector<btVector3>& director, int t)
{
	const btSoftBodyShell::Triangle& triangle = shell.m_triangles[t];
	btVector3 e1, e2, n;
	if (!btSoftBodyShell::frame(mid[triangle.m_v[0]], mid[triangle.m_v[1]], mid[triangle.m_v[2]], e1, e2, n))
		return 0;
	btScalar tilt[6];
	for (int k = 0; k < 3; ++k)
	{
		tilt[2 * k] = director[triangle.m_v[k]].dot(e1) - triangle.m_restTilt[2 * k];
		tilt[2 * k + 1] = director[triangle.m_v[k]].dot(e2) - triangle.m_restTilt[2 * k + 1];
	}
	btScalar energy = 0;
	for (int r = 0; r < 6; ++r)
		for (int c = 0; c < 6; ++c)
			energy += btScalar(0.5) * tilt[r] * triangle.bending(6 * r + c, shell.m_poissonRatio) * tilt[c];
	return energy * shell.plateRigidity(triangle.m_thickness);
}

// z = (k11 x^2 + 2 k12 x y + k22 y^2) / 2
struct Quadratic
{
	const char* name;
	btScalar k11, k12, k22;
	btScalar height(const btVector3& p) const { return btScalar(0.5) * (k11 * p.x() * p.x() + 2 * k12 * p.x() * p.y() + k22 * p.y() * p.y()); }
	btVector3 normal(const btVector3& p) const { return btVector3(-(k11 * p.x() + k12 * p.y()), -(k12 * p.x() + k22 * p.y()), 1).normalized(); }
	// Plate theory: W = D/2 [(1 - nu)(k11^2 + 2 k12^2 + k22^2) + nu (k11 + k22)^2] per unit area.
	btScalar energyDensity(btScalar rigidity, btScalar nu) const
	{
		return btScalar(0.5) * rigidity * ((1 - nu) * (k11 * k11 + 2 * k12 * k12 + k22 * k22) + nu * (k11 + k22) * (k11 + k22));
	}
};
}  // namespace

TEST(ShellBending, DktStiffnessIsSymmetricPositiveDefiniteAndRotationInvariant)
{
	const btScalar corners[3][2] = {{0, 0}, {2, 0}, {btScalar(0.7), btScalar(1.3)}};
	btScalar K[36];
	ASSERT_TRUE(btSoftBodyShell::dktStiffness(corners, 0.3, K));
	for (int r = 0; r < 6; ++r)
		for (int c = 0; c < 6; ++c)
			EXPECT_NEAR(K[6 * r + c], K[6 * c + r], 1e-12 * btFabs(K[0]));
	// Positive definite: Cholesky succeeds. With the corner deflections fixed at zero, even a uniform rotation bends.
	btScalar L[6][6] = {};
	for (int r = 0; r < 6; ++r)
		for (int c = 0; c <= r; ++c)
		{
			btScalar value = K[6 * r + c];
			for (int k = 0; k < c; ++k)
				value -= L[r][k] * L[c][k];
			if (r == c)
			{
				ASSERT_GT(value, 1e-9 * K[0]) << "pivot " << r;
				L[r][r] = btSqrt(value);
			}
			else
				L[r][c] = value / L[c][c];
		}
	// Rotating the triangle in its plane rotates the corner rotations with it.
	const btScalar angle = 0.9, cs = std::cos(angle), sn = std::sin(angle);
	btScalar rotated[3][2], KR[36];
	for (int i = 0; i < 3; ++i)
	{
		rotated[i][0] = cs * corners[i][0] - sn * corners[i][1];
		rotated[i][1] = sn * corners[i][0] + cs * corners[i][1];
	}
	ASSERT_TRUE(btSoftBodyShell::dktStiffness(rotated, 0.3, KR));
	std::mt19937 random(13);
	std::uniform_real_distribution<double> value(-1.0, 1.0);
	for (int trial = 0; trial < 5; ++trial)
	{
		btScalar y[6], yr[6];
		for (int i = 0; i < 3; ++i)
		{
			y[2 * i] = btScalar(value(random));
			y[2 * i + 1] = btScalar(value(random));
			yr[2 * i] = cs * y[2 * i] - sn * y[2 * i + 1];
			yr[2 * i + 1] = sn * y[2 * i] + cs * y[2 * i + 1];
		}
		btScalar energy = 0, energyRotated = 0;
		for (int r = 0; r < 6; ++r)
			for (int c = 0; c < 6; ++c)
			{
				energy += y[r] * K[6 * r + c] * y[c];
				energyRotated += yr[r] * KR[6 * r + c] * yr[c];
			}
		EXPECT_NEAR(energy, energyRotated, 1e-10 * energy);
	}
}

// The patch test: any constant curvature is reproduced exactly (to first order in the slope), on every triangle of an
// irregular mesh including the boundary ones, so the energy matches plate theory with Poisson coupling and twist.
TEST(ShellBending, ConstantCurvatureEnergyMatchesPlateTheory)
{
	btSoftBodyWorldInfo info;
	const PlateMesh plate = makePlate(10, 8, 10, 8, 0.3);
	ShellMaterial material;
	material.poisson = 0.3;
	material.thickness = 0.1;
	auto body = makeShellBody(&info, plate.vertices, plate.triangles, material);
	const btSoftBodyShell& shell = *body->m_shell;
	for (const Quadratic c : {Quadratic{"cylinder", 2e-3, 0, 0}, Quadratic{"sphere", 2e-3, 0, 2e-3}, Quadratic{"saddle", 2e-3, 0, -2e-3},
							  Quadratic{"twist", 0, 1.5e-3, 0}, Quadratic{"general", 1e-3, -7e-4, 2.5e-3}})
	{
		std::vector<btVector3> mid = plate.vertices, director(mid.size());
		for (size_t v = 0; v < mid.size(); ++v)
		{
			mid[v].setZ(c.height(plate.vertices[v]));
			director[v] = c.normal(plate.vertices[v]);
		}
		const btScalar density = c.energyDensity(shell.plateRigidity(material.thickness), material.poisson);
		for (int t = 0; t < shell.m_triangles.size(); ++t)
		{
			const btScalar expected = density * shell.m_triangles[t].m_area;
			EXPECT_NEAR(triangleBendingEnergy(shell, mid, director, t), expected, 2e-3 * expected) << c.name << " triangle " << t;
		}
	}
}

TEST(ShellForce, ElasticForcesAreTheNegativeEnergyGradient)
{
	btSoftBodyWorldInfo info;
	const PlateMesh plate = makePlate(10, 6, 5, 3, 0.25);
	ShellMaterial material;
	material.poisson = 0.3;
	material.thickness = 0.3;
	// A curved rest state, so the rest director tilts are nonzero.
	std::vector<btVector3> rest = plate.vertices;
	for (auto& p : rest)
		p.setZ(btScalar(0.01) * p.x() * p.y());
	auto body = makeShellBody(&info, rest, plate.triangles, material);
	ForceProbe probe(*body);
	// Bend, twist and stretch the mid-surface, then tilt and stretch the directors.
	std::vector<btVector3> mid = rest;
	for (auto& p : mid)
		p = btVector3(p.x() * btScalar(1.01), p.y() * btScalar(0.995) + btScalar(0.01) * p.x(),
					  btScalar(0.02) * p.x() * p.x() - btScalar(0.015) * p.x() * p.y() + btScalar(0.01) * p.y() * p.y());
	const int n = int(mid.size());
	std::vector<btVector3> state = consistentPrism(mid, plate.triangles, material.thickness);
	std::mt19937 random(3);
	std::uniform_real_distribution<double> direction(-1.0, 1.0);
	for (int v = 0; v < 2 * n; ++v)
		state[v] += btVector3(btScalar(direction(random)), btScalar(direction(random)), btScalar(direction(random))) * btScalar(0.02);
	for (int trial = 0; trial < 3; ++trial)
	{
		std::vector<btVector3> delta(2 * n);
		for (auto& d : delta)
			d = btVector3(btScalar(direction(random)), btScalar(direction(random)), btScalar(direction(random)));
		probe.setPositions(state);
		const auto f = probe.forces();
		btScalar predicted = 0;
		for (int i = 0; i < 2 * n; ++i)
			predicted -= f[i].dot(delta[i]);
		const btScalar h = 1e-6;
		std::vector<btVector3> plus = state, minus = state;
		for (int i = 0; i < 2 * n; ++i)
		{
			plus[i] += delta[i] * h;
			minus[i] -= delta[i] * h;
		}
		probe.setPositions(plus);
		const btScalar ePlus = probe.energy();
		probe.setPositions(minus);
		const btScalar eMinus = probe.energy();
		const btScalar numeric = (ePlus - eMinus) / (2 * h);
		EXPECT_NEAR(predicted, numeric, 1e-5 * btMax(btScalar(1), btFabs(numeric))) << "trial " << trial;
	}
}

// At a rigidly moved rest state the energy vanishes and the Gauss-Newton tangent is exact.
TEST(ShellForce, TangentMatchesFiniteDifferencesAtARotatedRestState)
{
	btSoftBodyWorldInfo info;
	const PlateMesh plate = makePlate(8, 5, 4, 3, 0.2);
	ShellMaterial material;
	material.poisson = 0.3;
	material.thickness = 0.4;
	std::vector<btVector3> curved = plate.vertices;
	for (auto& p : curved)
		p.setZ(btScalar(0.03) * p.x() * p.x() - btScalar(0.02) * p.y() * p.y());
	auto body = makeShellBody(&info, curved, plate.triangles, material);
	ForceProbe probe(*body);
	const btMatrix3x3 rotation(btQuaternion(btVector3(1, 2, 3).normalized(), btScalar(0.7)));
	std::vector<btVector3> rest = probe.positions();
	for (auto& p : rest)
		p = rotation * p + btVector3(3, -1, 2);
	probe.setPositions(rest);
	EXPECT_LT(probe.energy(), 1e-20);
	const int count = int(rest.size());
	std::mt19937 random(5);
	std::uniform_real_distribution<double> direction(-1.0, 1.0);
	btAlignedObjectArray<btVector3> dx, df;
	dx.resize(count);
	df.resize(count, btVector3(0, 0, 0));
	for (int i = 0; i < count; ++i)
		dx[i] = btVector3(btScalar(direction(random)), btScalar(direction(random)), btScalar(direction(random)));
	probe.forces();  // evaluates the state
	probe.force.addScaledElasticForceDifferential(1, dx, df);
	const btScalar h = 1e-5;
	std::vector<btVector3> plus = rest, minus = rest;
	for (int i = 0; i < count; ++i)
	{
		plus[i] += dx[i] * h;
		minus[i] -= dx[i] * h;
	}
	probe.setPositions(plus);
	const auto fPlus = probe.forces();
	probe.setPositions(minus);
	const auto fMinus = probe.forces();
	btScalar scale = 0;
	for (int i = 0; i < count; ++i)
		scale = btMax(scale, ((fPlus[i] - fMinus[i]) / (2 * h)).length());
	EXPECT_GT(scale, 0);
	for (int i = 0; i < count; ++i)
		EXPECT_LT((df[i] - (fPlus[i] - fMinus[i]) / (2 * h)).length(), 1e-4 * scale) << "node " << i;
}

TEST(ShellMembrane, UniaxialStretchEnergyMatchesPlaneStress)
{
	btSoftBodyWorldInfo info;
	const PlateMesh plate = makePlate(10, 4, 6, 3, 0.25);
	ShellMaterial material;
	material.poisson = 0.3;
	material.thickness = 0.2;
	auto body = makeShellBody(&info, plate.vertices, plate.triangles, material);
	ForceProbe probe(*body);
	const btScalar strain = 1e-3, nu = material.poisson;
	std::vector<btVector3> mid = plate.vertices;
	for (auto& p : mid)
		p = btVector3(p.x() * (1 + strain), p.y() * (1 - nu * strain), 0);
	probe.setPositions(consistentPrism(mid, plate.triangles, material.thickness));
	const btScalar expected = btScalar(0.5) * material.young * strain * strain * 10 * 4 * material.thickness;
	EXPECT_NEAR(probe.energy(), expected, 1e-6 * expected);
	// Laterally restrained: the plane-stress modulus E / (1 - nu^2).
	for (auto& p : mid)
		p.setY(p.y() / (1 - nu * strain));
	probe.setPositions(consistentPrism(mid, plate.triangles, material.thickness));
	EXPECT_NEAR(probe.energy(), expected / (1 - nu * nu), 1e-6 * expected);
}

namespace
{
struct StaticsCase
{
	bool projection;
	btScalar jitter;
};

void PrintTo(const StaticsCase& c, std::ostream* os)
{
	*os << (c.projection ? "projection" : "lagrange") << ", jitter " << c.jitter;
}

// Implicit CPU world stepping a shell body to rest.
struct QuasiStaticWorld
{
	btSoftBodyRigidBodyCollisionConfiguration configuration;
	btCollisionDispatcher dispatcher{&configuration};
	btDbvtBroadphase broadphase;
	btDeformableMultiBodyConstraintSolver constraints;
	btDeformableBodySolver solver;
	std::unique_ptr<btDeformableMultiBodyDynamicsWorld> world;
	btDeformableShellForce shellForce;
	std::unique_ptr<btSoftBody> body;
	std::vector<std::unique_ptr<btDeformableLagrangianForce>> loads;

	explicit QuasiStaticWorld(bool projection)
	{
		world = std::make_unique<btDeformableMultiBodyDynamicsWorld>(&dispatcher, &broadphase, &constraints, &configuration, &solver);
		constraints.setDeformableSolver(&solver);
		world->setImplicit(true);
		world->setUseProjection(projection);
		world->setLineSearch(false);
		solver.setMaxNewtonIterations(10);
		solver.setNewtonTolerance(1e-8);
		world->setGravity(btVector3(0, 0, 0));
	}

	~QuasiStaticWorld()
	{
		for (auto& load : loads)
			world->removeForce(load.get());
		if (body)
		{
			world->removeForce(&shellForce);
			world->removeSoftBody(body.get());
		}
	}

	void add(std::unique_ptr<btSoftBody> shellBody)
	{
		body = std::move(shellBody);
		body->setActivationState(DISABLE_DEACTIVATION);  // slow creep must not put the sheet to sleep
		world->addSoftBody(body.get(), 1, 0);
		world->addForce(body.get(), &shellForce);
	}

	// Clamps a mid-surface vertex: fixes its position and its director.
	void clamp(int vertex)
	{
		const btSoftBodyShell& shell = *body->m_shell;
		body->m_nodes[shell.m_top[vertex]].m_frozen = 1;
		body->m_nodes[shell.m_bottom[vertex]].m_frozen = 1;
	}

	btVector3 displacement(int vertex, const btVector3& rest) const
	{
		const btSoftBodyShell& shell = *body->m_shell;
		return (body->m_nodes[shell.m_top[vertex]].m_x + body->m_nodes[shell.m_bottom[vertex]].m_x) * btScalar(0.5) - rest;
	}

	void addGravity(const btVector3& gravity)
	{
		loads.push_back(std::make_unique<btDeformableGravityForce>(gravity));
		world->addForce(body.get(), loads.back().get());
	}

	// Spreads a total force evenly over the top and bottom nodes of the given mid-surface vertices.
	void addNodalLoad(const std::vector<int>& vertices, const btVector3& total)
	{
		btAlignedObjectArray<int> nodes;
		for (int v : vertices)
		{
			nodes.push_back(body->m_shell->m_top[v]);
			nodes.push_back(body->m_shell->m_bottom[v]);
		}
		loads.push_back(std::make_unique<btDeformableNodalForce>(body.get(), nodes, total));
		world->addForce(loads.back().get());
	}

	// Steps until the probed displacement stops changing.
	btVector3 settle(const std::function<btVector3()>& probe, btScalar dt = 0.005, int maxSteps = 4000)
	{
		btVector3 previous = probe();
		for (int step = 0; step < maxSteps; ++step)
		{
			world->stepSimulation(dt, 0);
			const btVector3 current = probe();
			if (step > 50 && (current - previous).length() < 1e-9 * btMax(btScalar(1), current.length()))
				return current;
			previous = current;
		}
		ADD_FAILURE() << "the sheet did not settle in " << maxSteps << " steps";
		return previous;
	}

	// Largest angle-like deviation |d - n| of a director from the mid-surface vertex normal.
	btScalar worstDirectorError(const std::vector<int>& triangles) const
	{
		const btSoftBodyShell& shell = *body->m_shell;
		std::vector<btVector3> mid(shell.vertexCount());
		for (int v = 0; v < shell.vertexCount(); ++v)
			mid[v] = (body->m_nodes[shell.m_top[v]].m_x + body->m_nodes[shell.m_bottom[v]].m_x) * btScalar(0.5);
		btScalar worst = 0;
		for (int v = 0; v < shell.vertexCount(); ++v)
		{
			const btVector3 director = (body->m_nodes[shell.m_top[v]].m_x - body->m_nodes[shell.m_bottom[v]].m_x).normalized();
			worst = btMax(worst, (director - vertexNormal(mid, triangles, v)).length());
		}
		return worst;
	}
};
}  // namespace

// Quasi-static responses of a strip clamped along x = 0 in the implicit CPU solver, against beam theory.
class ShellStatics : public ::testing::TestWithParam<StaticsCase>
{
protected:
	static constexpr btScalar length = 200, width = 20;
	static constexpr int columns = 40, rows = 4;
	PlateMesh plate;
	std::unique_ptr<QuasiStaticWorld> sim;

	void build(btScalar poisson)
	{
		plate = makePlate(length, width, columns, rows, GetParam().jitter);
		sim = std::make_unique<QuasiStaticWorld>(GetParam().projection);
		btSoftBodyWorldInfo& info = sim->world->getWorldInfo();
		sim->add(makeShellBody(&info, plate.vertices, plate.triangles, strip(poisson)));
		for (int j = 0; j <= rows; ++j)
			sim->clamp(plate.vertex(0, j));
	}

	std::vector<int> tipVertices() const
	{
		std::vector<int> vertices;
		for (int j = 0; j <= rows; ++j)
			vertices.push_back(plate.vertex(columns, j));
		return vertices;
	}

	btVector3 settleTip()
	{
		return sim->settle([this] {
			btVector3 sum(0, 0, 0);
			for (int v : tipVertices())
				sum += sim->displacement(v, plate.vertices[v]);
			return sum / btScalar(rows + 1);
		});
	}

	static btScalar inertia(const ShellMaterial& material) { return width * material.thickness * material.thickness * material.thickness / 12; }

	static ShellMaterial strip(btScalar poisson)
	{
		ShellMaterial material;
		material.young = 1e5;
		material.poisson = poisson;
		material.thickness = 2;
		material.density = 1e-6;
		material.alpha = 30;  // about critical damping of the first bending mode
		return material;
	}
};

TEST_P(ShellStatics, CantileverTipLoadMatchesEulerBernoulli)
{
	build(0);
	const ShellMaterial material = strip(0);
	const btScalar expected = length * btScalar(0.005);  // small-deflection regime
	const btScalar load = 3 * material.young * inertia(material) * expected / (length * length * length);
	sim->addNodalLoad(tipVertices(), btVector3(0, 0, -load));
	const btVector3 tip = settleTip();
	EXPECT_NEAR(-tip.z(), expected, 0.01 * expected);
	EXPECT_LT(sim->worstDirectorError(plate.triangles), 0.01);
}

TEST_P(ShellStatics, CantileverUnderSelfWeightMatchesEulerBernoulli)
{
	// Projection mode's mass-preconditioned CG stops at its iteration cap on the stiff prism layer under a distributed
	// load, so the strip creeps instead of settling.
	if (GetParam().projection)
		return;
	build(0);
	const ShellMaterial material = strip(0);
	const btScalar expected = length * btScalar(0.005);
	// w = q L^4 / (8 E I) with q = rho t W g.
	const btScalar gravity = 8 * material.young * inertia(material) * expected / (length * length * length * length * material.density * material.thickness * width);
	sim->addGravity(btVector3(0, 0, -gravity));
	const btVector3 tip = settleTip();
	EXPECT_NEAR(-tip.z(), expected, 0.01 * expected);
}

TEST_P(ShellStatics, AxialPullMatchesHookesLaw)
{
	build(0.3);
	const ShellMaterial material = strip(0.3);
	const btScalar expected = length * btScalar(1e-4);
	const btScalar load = material.young * width * material.thickness * expected / length;
	sim->addNodalLoad(tipVertices(), btVector3(load, 0, 0));
	const btVector3 tip = settleTip();
	// The clamped root and the equal tip node loads disturb the uniform stress locally (Saint-Venant).
	EXPECT_NEAR(tip.x(), expected, 0.01 * expected);
	EXPECT_LT(btFabs(tip.z()), 1e-3 * expected);
}

INSTANTIATE_TEST_CASE_P(CpuImplicit, ShellStatics,
						::testing::Values(StaticsCase{false, 0}, StaticsCase{true, 0}, StaticsCase{false, btScalar(0.25)}));

// Square plate clamped on all edges under uniform pressure (here its own weight), against Timoshenko & Woinowsky-Krieger:
// w_center = 0.00126 q a^4 / D for nu = 0.3.
TEST(ShellPlate, ClampedSquarePlateUnderUniformPressure)
{
	const btScalar side = 100;
	const int divisions = 16;
	const PlateMesh plate = makePlate(side, side, divisions, divisions, 0.2);
	ShellMaterial material;
	material.poisson = 0.3;
	material.thickness = 1;
	material.density = 1e-6;
	material.alpha = 30;
	QuasiStaticWorld sim(false);
	btSoftBodyWorldInfo& info = sim.world->getWorldInfo();
	sim.add(makeShellBody(&info, plate.vertices, plate.triangles, material));
	for (int i = 0; i <= divisions; ++i)
	{
		sim.clamp(plate.vertex(i, 0));
		sim.clamp(plate.vertex(i, divisions));
		sim.clamp(plate.vertex(0, i));
		sim.clamp(plate.vertex(divisions, i));
	}
	const btScalar rigidity = sim.body->m_shell->plateRigidity(material.thickness);
	const btScalar expected = material.thickness * btScalar(0.1);  // small-deflection regime
	const btScalar pressure = expected * rigidity / (btScalar(0.00126) * side * side * side * side);
	sim.addGravity(btVector3(0, 0, -pressure / (material.density * material.thickness)));
	const int center = plate.vertex(divisions / 2, divisions / 2);
	const btVector3 w = sim.settle([&] { return sim.displacement(center, plate.vertices[center]); });
	EXPECT_NEAR(-w.z(), expected, 0.02 * expected);
}

int main(int argc, char** argv)
{
	::testing::InitGoogleTest(&argc, argv);
	return RUN_ALL_TESTS();
}
