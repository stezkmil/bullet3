#include "btDeformableShellForce.h"

#define EIGEN_MPL2_ONLY
// Bullet links statically into hosts with their own Eigen; a private namespace keeps the two versions'
// template instantiations from being merged by the linker.
#define Eigen btShellEigen
#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>

#include <vector>

// Factorization of one shell body's implicit matrix over its free nodes.
struct btDeformableShellForce::DirectSolver
{
	const btSoftBody* body = nullptr;
	std::vector<int> unknown;  // body node -> first of its three unknowns, or -1 when the node is fixed
	Eigen::SimplicialLDLT<Eigen::SparseMatrix<double> > factor;
	bool ready = false;
};

btDeformableShellForce::btDeformableShellForce()
{
}

btDeformableShellForce::~btDeformableShellForce()
{
	for (int i = 0; i < m_directSolvers.size(); ++i)
		delete m_directSolvers[i];
}

void btDeformableShellForce::prepareDirectSolve(btScalar dt)
{
	BT_PROFILE("shellDirectFactorization");
	ensureState();
	for (int i = m_softBodies.size(); i < m_directSolvers.size(); ++i)
		delete m_directSolvers[i];
	const int previous = m_directSolvers.size();
	m_directSolvers.resize(m_softBodies.size());
	for (int i = previous; i < m_directSolvers.size(); ++i)
		m_directSolvers[i] = new DirectSolver;
	for (int b = 0; b < m_softBodies.size(); ++b)
	{
		DirectSolver& solver = *m_directSolvers[b];
		const btSoftBody* body = m_softBodies[b];
		solver.body = body;
		solver.ready = false;
		if (!simulated(body))
			continue;
		const btSoftBodyShell& shell = *body->m_shell;
		solver.unknown.assign(body->m_nodes.size(), -1);
		int unknowns = 0;
		for (int n = 0; n < body->m_nodes.size(); ++n)
			if (body->m_nodes[n].m_frozen <= 0 && body->m_nodes[n].m_im > 0)
			{
				solver.unknown[n] = unknowns;
				unknowns += 3;
			}
		if (!unknowns)
			continue;

		// A = (1 + dt alpha) M + (dt^2 + dt beta) K, matching addImplicitForceDifferential.
		std::vector<Eigen::Triplet<double> > entries;
		entries.reserve(size_t(shell.m_triangles.size()) * 36 * 9 + size_t(unknowns));
		for (int n = 0; n < body->m_nodes.size(); ++n)
			if (solver.unknown[n] >= 0)
				for (int d = 0; d < 3; ++d)
					entries.emplace_back(solver.unknown[n] + d, solver.unknown[n] + d, double((1 + dt * shell.m_dampingAlpha) / body->m_nodes[n].m_im));
		const double stiffnessScale = double(dt * dt + dt * shell.m_dampingBeta);
		assembleTangent(*body, m_state[b], [&](int a, int c, const btMatrix3x3& block) {
			const int row = solver.unknown[a], column = solver.unknown[c];
			if (row < 0 || column < 0)
				return;
			for (int r = 0; r < 3; ++r)
				for (int k = 0; k < 3; ++k)
					if (block[r][k] != 0)
						entries.emplace_back(row + r, column + k, stiffnessScale * double(block[r][k]));
		});
		Eigen::SparseMatrix<double> matrix(unknowns, unknowns);
		matrix.setFromTriplets(entries.begin(), entries.end());
		solver.factor.compute(matrix);
		solver.ready = solver.factor.info() == Eigen::Success;
	}
}

bool btDeformableShellForce::applyDirectSolve(const TVStack& x, TVStack& b)
{
	bool applied = false;
	for (int s = 0; s < m_directSolvers.size() && s < m_softBodies.size(); ++s)
	{
		DirectSolver& solver = *m_directSolvers[s];
		const btSoftBody* body = m_softBodies[s];
		if (!solver.ready || solver.body != body || int(solver.unknown.size()) != body->m_nodes.size())
			continue;
		Eigen::VectorXd rhs(solver.factor.rows());
		for (int n = 0; n < body->m_nodes.size(); ++n)
			if (solver.unknown[n] >= 0)
				for (int d = 0; d < 3; ++d)
					rhs[solver.unknown[n] + d] = double(x[body->m_nodes[n].index][d]);
		const Eigen::VectorXd solution = solver.factor.solve(rhs);
		for (int n = 0; n < body->m_nodes.size(); ++n)
			if (solver.unknown[n] >= 0)
			{
				const int u = solver.unknown[n];
				b[body->m_nodes[n].index] = btVector3(btScalar(solution[u]), btScalar(solution[u + 1]), btScalar(solution[u + 2]));
			}
		applied = true;
	}
	return applied;
}
