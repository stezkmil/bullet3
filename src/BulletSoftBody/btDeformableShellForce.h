#ifndef BT_DEFORMABLE_SHELL_FORCE_H
#define BT_DEFORMABLE_SHELL_FORCE_H

#include "btDeformableLagrangianForce.h"
#include "btSoftBodyShell.h"
#include "btSoftBodyInternals.h"
#include "LinearMath/btQuickprof.h"

// Thin-shell elasticity for soft bodies carrying a btSoftBodyShell (see btSoftBodyShell.h). Material and
// damping come from each body's shell, so one force object serves every shell body of a world.
// The tangent keeps the membrane rotation frozen and uses the Gauss-Newton bending and thickness terms
// (J^T K J), all positive semi-definite; residuals always use the exact forces.
class btDeformableShellForce : public btDeformableLagrangianForce
{
public:
	typedef btAlignedObjectArray<btVector3> TVStack;

	struct TriangleState
	{
		btVector3 r0, r1;            // corotation columns
		btVector3 stress0, stress1;  // first Piola stress columns, per unit area and thickness
		bool valid;
		bool bending;
		btScalar tilt[6];                     // corner director tilts minus their rest values
		btVector3 jTop[6][3], jBottom[6][3];  // d tilt[r] / dx of the corners' top and bottom nodes
	};
	struct BodyState
	{
		const btSoftBody* body;
		btAlignedObjectArray<btVector3> mid;
		btAlignedObjectArray<TriangleState> triangles;
	};

	btAlignedObjectArray<BodyState> m_state;

	btDeformableShellForce();
	virtual ~btDeformableShellForce();

	virtual btDeformableLagrangianForceType getForceType()
	{
		return BT_SHELL_FORCE;
	}

	virtual btScalar getYoungsModulus() const
	{
		for (int i = 0; i < m_softBodies.size(); ++i)
			if (m_softBodies[i]->m_shell)
				return m_softBodies[i]->m_shell->m_youngsModulus;
		return 0;
	}

	virtual btScalar getPoissonRatio() const
	{
		for (int i = 0; i < m_softBodies.size(); ++i)
			if (m_softBodies[i]->m_shell)
				return m_softBodies[i]->m_shell->m_poissonRatio;
		return 0;
	}

	static bool simulated(const btSoftBody* body)
	{
		return body->m_shell && body->isActive() && !body->isStaticObject();
	}

	// Tilts of the corner directors in the triangle frame and their gradients. A tilt a.e1 + b.e2 varies with the
	// director and, through the frame, with the mid-surface: alpha.du + gamma.dc with u = x1 - x0, c = u x (x2 - x0).
	static bool bendingGeometry(const btSoftBodyShell& shell, const btSoftBodyShell::Triangle& triangle, const btSoftBody& body,
								const btAlignedObjectArray<btVector3>& mid, TriangleState& ts)
	{
		const btVector3& x0 = mid[triangle.m_v[0]];
		const btVector3 u = mid[triangle.m_v[1]] - x0, v = mid[triangle.m_v[2]] - x0;
		btVector3 e1, e2, n;
		if (!btSoftBodyShell::frame(x0, mid[triangle.m_v[1]], mid[triangle.m_v[2]], e1, e2, n))
			return false;
		const btScalar lu = u.length(), lc = u.cross(v).length();
		for (int i = 0; i < 3; ++i)
		{
			const int vertex = triangle.m_v[i];
			const btScalar thickness = shell.m_thickness[vertex];
			const btVector3 director = (body.m_nodes[shell.m_top[vertex]].m_q - body.m_nodes[shell.m_bottom[vertex]].m_q) / thickness;
			for (int component = 0; component < 2; ++component)
			{
				const int row = 2 * i + component;
				const btVector3& axis = component == 0 ? e1 : e2;
				ts.tilt[row] = director.dot(axis) - triangle.m_restTilt[row];
				const btVector3 a = component == 0 ? director : btVector3(0, 0, 0);
				const btVector3 b = component == 1 ? director : btVector3(0, 0, 0);
				btVector3 alpha = a + b.cross(n);
				alpha = (alpha - e1 * e1.dot(alpha)) / lu;
				btVector3 gamma = e1.cross(b);
				gamma = (gamma - n * n.dot(gamma)) / lc;
				btVector3 g[3];
				g[1] = alpha + v.cross(gamma);
				g[2] = gamma.cross(u);
				g[0] = -g[1] - g[2];
				for (int k = 0; k < 3; ++k)
				{
					ts.jTop[row][k] = g[k] * btScalar(0.5);
					ts.jBottom[row][k] = g[k] * btScalar(0.5);
				}
				ts.jTop[row][i] += axis / thickness;
				ts.jBottom[row][i] -= axis / thickness;
			}
		}
		return true;
	}

	// Geometry, corotations and director tilts at the node positions m_q.
	void evaluateGeometry()
	{
		m_state.resize(m_softBodies.size());
		for (int b = 0; b < m_softBodies.size(); ++b)
		{
			BodyState& state = m_state[b];
			const btSoftBody* body = m_softBodies[b];
			state.body = body;
			if (!simulated(body))
				continue;
			const btSoftBodyShell& shell = *body->m_shell;
			const int vertices = shell.vertexCount();
			state.mid.resize(vertices);
			for (int v = 0; v < vertices; ++v)
				state.mid[v] = (body->m_nodes[shell.m_top[v]].m_q + body->m_nodes[shell.m_bottom[v]].m_q) * btScalar(0.5);
			const btScalar mu = shell.membraneMu(), lambda = shell.membraneLambda();
			state.triangles.resize(shell.m_triangles.size());
			for (int t = 0; t < shell.m_triangles.size(); ++t)
			{
				const btSoftBodyShell::Triangle& triangle = shell.m_triangles[t];
				TriangleState& ts = state.triangles[t];
				ts.bending = triangle.m_valid && bendingGeometry(shell, triangle, *body, state.mid, ts);
				const btVector3& x0 = state.mid[triangle.m_v[0]];
				const btVector3 d1 = state.mid[triangle.m_v[1]] - x0;
				const btVector3 d2 = state.mid[triangle.m_v[2]] - x0;
				ts.valid = triangle.m_valid && corotation(triangle, d1, d2, ts);
				if (!ts.valid)
					continue;
				const btVector3 f0 = d1 * triangle.m_invRest[0] + d2 * triangle.m_invRest[2];
				const btVector3 f1 = d1 * triangle.m_invRest[1] + d2 * triangle.m_invRest[3];
				btScalar e00 = ts.r0.dot(f0) - 1, e11 = ts.r1.dot(f1) - 1;
				btScalar e01 = btScalar(0.5) * (ts.r0.dot(f1) + ts.r1.dot(f0));
				const btScalar trace = e00 + e11;
				const btScalar s00 = 2 * mu * e00 + lambda * trace, s11 = 2 * mu * e11 + lambda * trace, s01 = 2 * mu * e01;
				ts.stress0 = ts.r0 * s00 + ts.r1 * s01;
				ts.stress1 = ts.r0 * s01 + ts.r1 * s11;
			}
		}
	}

	// Polar factor R of the 3x2 deformation gradient F = R S.
	static bool corotation(const btSoftBodyShell::Triangle& triangle, const btVector3& d1, const btVector3& d2, TriangleState& ts)
	{
		const btVector3 f0 = d1 * triangle.m_invRest[0] + d2 * triangle.m_invRest[2];
		const btVector3 f1 = d1 * triangle.m_invRest[1] + d2 * triangle.m_invRest[3];
		const btScalar c00 = f0.length2(), c01 = f0.dot(f1), c11 = f1.length2();
		const btScalar detC = c00 * c11 - c01 * c01;
		const btScalar traceC = c00 + c11;
		if (traceC <= 0)
			return false;
		if (detC > btScalar(1e-12) * traceC * traceC)
		{
			const btScalar s = btSqrt(detC);
			const btScalar tau = btSqrt(traceC + 2 * s);
			const btScalar s00 = (c00 + s) / tau, s01 = c01 / tau, s11 = (c11 + s) / tau;
			const btScalar detS = s00 * s11 - s01 * s01;
			ts.r0 = (f0 * s11 - f1 * s01) / detS;
			ts.r1 = (f1 * s00 - f0 * s01) / detS;
			return true;
		}
		// Collapsed element: any orthonormal frame containing the surviving direction.
		const btVector3 dominant = c00 >= c11 ? f0 : f1;
		const btVector3 r = dominant.normalized();
		btVector3 other = (c00 >= c11 ? f1 : f0) - r * r.dot(c00 >= c11 ? f1 : f0);
		if (other.length2() <= SIMD_EPSILON * dominant.length2())
		{
			btVector3 a, c;
			btPlaneSpace1(r, a, c);
			other = a;
		}
		other.normalize();
		ts.r0 = c00 >= c11 ? r : other;
		ts.r1 = c00 >= c11 ? other : r;
		return true;
	}

	bool stateReady() const
	{
		if (m_state.size() != m_softBodies.size())
			return false;
		for (int b = 0; b < m_softBodies.size(); ++b)
			if (m_state[b].body != m_softBodies[b])
				return false;
		return true;
	}

	void ensureState()
	{
		if (!stateReady())
			evaluateGeometry();
	}

	static btVector3 rowGradient(const btSoftBodyShell::Triangle& triangle, int node, btScalar& g0, btScalar& g1)
	{
		if (node == 1)
		{
			g0 = triangle.m_invRest[0];
			g1 = triangle.m_invRest[1];
		}
		else if (node == 2)
		{
			g0 = triangle.m_invRest[2];
			g1 = triangle.m_invRest[3];
		}
		else
		{
			g0 = -triangle.m_invRest[0] - triangle.m_invRest[2];
			g1 = -triangle.m_invRest[1] - triangle.m_invRest[3];
		}
		return btVector3(g0, g1, 0);
	}

	// Moments D K y of a triangle for tilt-space input y.
	static void bendingMoments(const btSoftBodyShell& shell, const btSoftBodyShell::Triangle& triangle, const btScalar* y, btScalar* moments)
	{
		const btScalar rigidity = shell.plateRigidity(triangle.m_thickness);
		for (int r = 0; r < 6; ++r)
		{
			btScalar m = 0;
			for (int c = 0; c < 6; ++c)
				m += triangle.bending(6 * r + c, shell.m_poissonRatio) * y[c];
			moments[r] = m * rigidity;
		}
	}

	// Adds the membrane forces -dW/dm per mid-surface vertex to midForce and returns the membrane energy.
	btScalar accumulateMembraneForces(const btSoftBody& body, const BodyState& state, btAlignedObjectArray<btVector3>& midForce) const
	{
		const btSoftBodyShell& shell = *body.m_shell;
		const btScalar mu = shell.membraneMu(), lambda = shell.membraneLambda();
		btScalar energy = 0;
		for (int t = 0; t < shell.m_triangles.size(); ++t)
		{
			const btSoftBodyShell::Triangle& triangle = shell.m_triangles[t];
			const TriangleState& ts = state.triangles[t];
			if (!ts.valid)
				continue;
			const btScalar weight = triangle.m_area * triangle.m_thickness;
			for (int k = 0; k < 3; ++k)
			{
				btScalar g0, g1;
				rowGradient(triangle, k, g0, g1);
				midForce[triangle.m_v[k]] -= (ts.stress0 * g0 + ts.stress1 * g1) * weight;
			}
			const btVector3 d1 = state.mid[triangle.m_v[1]] - state.mid[triangle.m_v[0]];
			const btVector3 d2 = state.mid[triangle.m_v[2]] - state.mid[triangle.m_v[0]];
			const btVector3 f0 = d1 * triangle.m_invRest[0] + d2 * triangle.m_invRest[2];
			const btVector3 f1 = d1 * triangle.m_invRest[1] + d2 * triangle.m_invRest[3];
			const btScalar e00 = ts.r0.dot(f0) - 1, e11 = ts.r1.dot(f1) - 1, e01 = btScalar(0.5) * (ts.r0.dot(f1) + ts.r1.dot(f0));
			energy += weight * (mu * (e00 * e00 + 2 * e01 * e01 + e11 * e11) + btScalar(0.5) * lambda * (e00 + e11) * (e00 + e11));
		}
		return energy;
	}

	// Adds -K_membrane * input on the mid-surface, with input given per mid-surface vertex.
	void accumulateMembraneDifferential(const btSoftBody& body, const BodyState& state, const btAlignedObjectArray<btVector3>& input, btAlignedObjectArray<btVector3>& output) const
	{
		const btSoftBodyShell& shell = *body.m_shell;
		const btScalar mu = shell.membraneMu(), lambda = shell.membraneLambda();
		for (int t = 0; t < shell.m_triangles.size(); ++t)
		{
			const btSoftBodyShell::Triangle& triangle = shell.m_triangles[t];
			const TriangleState& ts = state.triangles[t];
			if (!ts.valid)
				continue;
			const btVector3& x0 = input[triangle.m_v[0]];
			const btVector3 d1 = input[triangle.m_v[1]] - x0, d2 = input[triangle.m_v[2]] - x0;
			const btVector3 f0 = d1 * triangle.m_invRest[0] + d2 * triangle.m_invRest[2];
			const btVector3 f1 = d1 * triangle.m_invRest[1] + d2 * triangle.m_invRest[3];
			const btScalar m00 = ts.r0.dot(f0), m11 = ts.r1.dot(f1), m01 = btScalar(0.5) * (ts.r0.dot(f1) + ts.r1.dot(f0));
			const btScalar trace = m00 + m11;
			const btScalar s00 = 2 * mu * m00 + lambda * trace, s11 = 2 * mu * m11 + lambda * trace, s01 = 2 * mu * m01;
			const btVector3 p0 = ts.r0 * s00 + ts.r1 * s01;
			const btVector3 p1 = ts.r0 * s01 + ts.r1 * s11;
			const btScalar weight = triangle.m_area * triangle.m_thickness;
			for (int k = 0; k < 3; ++k)
			{
				btScalar g0, g1;
				rowGradient(triangle, k, g0, g1);
				output[triangle.m_v[k]] -= (p0 * g0 + p1 * g1) * weight;
			}
		}
	}

	// Adds scale * (-K) applied to per-node input: membrane (frozen rotation), bending J^T D K J and the
	// thickness spring along the director. With stiffnessDamping, each body's term is also scaled by its beta.
	template <typename Input>
	void addStiffnessProduct(btScalar scale, const Input& input, TVStack& out, bool stiffnessDamping = false)
	{
		ensureState();
		for (int b = 0; b < m_softBodies.size(); ++b)
		{
			const btSoftBody* body = m_softBodies[b];
			if (!simulated(body))
				continue;
			const btSoftBodyShell& shell = *body->m_shell;
			const btScalar bodyScale = stiffnessDamping ? scale * shell.m_dampingBeta : scale;
			if (bodyScale == 0)
				continue;
			const BodyState& state = m_state[b];
			const int vertices = shell.vertexCount();
			btAlignedObjectArray<btVector3> midInput, midOutput;
			midInput.resize(vertices);
			midOutput.resize(vertices, btVector3(0, 0, 0));
			for (int v = 0; v < vertices; ++v)
				midInput[v] = (input(body->m_nodes[shell.m_top[v]]) + input(body->m_nodes[shell.m_bottom[v]])) * btScalar(0.5);
			accumulateMembraneDifferential(*body, state, midInput, midOutput);
			for (int v = 0; v < vertices; ++v)
			{
				const btSoftBody::Node& top = body->m_nodes[shell.m_top[v]];
				const btSoftBody::Node& bottom = body->m_nodes[shell.m_bottom[v]];
				const btVector3 axis = (top.m_q - bottom.m_q).safeNormalize();
				const btVector3 thickness = axis * (axis.dot(input(top) - input(bottom)) * shell.thicknessStiffness(v));
				out[top.index] += (midOutput[v] * btScalar(0.5) - thickness) * bodyScale;
				out[bottom.index] += (midOutput[v] * btScalar(0.5) + thickness) * bodyScale;
			}
			for (int t = 0; t < shell.m_triangles.size(); ++t)
			{
				const btSoftBodyShell::Triangle& triangle = shell.m_triangles[t];
				const TriangleState& ts = state.triangles[t];
				if (!ts.bending)
					continue;
				btScalar y[6], moments[6];
				for (int r = 0; r < 6; ++r)
				{
					y[r] = 0;
					for (int k = 0; k < 3; ++k)
					{
						const int vertex = triangle.m_v[k];
						y[r] += ts.jTop[r][k].dot(input(body->m_nodes[shell.m_top[vertex]])) + ts.jBottom[r][k].dot(input(body->m_nodes[shell.m_bottom[vertex]]));
					}
				}
				bendingMoments(shell, triangle, y, moments);
				for (int k = 0; k < 3; ++k)
				{
					const int vertex = triangle.m_v[k];
					btVector3 top(0, 0, 0), bottom(0, 0, 0);
					for (int r = 0; r < 6; ++r)
					{
						top += ts.jTop[r][k] * moments[r];
						bottom += ts.jBottom[r][k] * moments[r];
					}
					out[body->m_nodes[shell.m_top[vertex]].index] -= top * bodyScale;
					out[body->m_nodes[shell.m_bottom[vertex]].index] -= bottom * bodyScale;
				}
			}
		}
	}

	virtual void addScaledForces(btScalar scale, TVStack& force)
	{
		addScaledElasticForce(scale, force);
		addScaledDampingForce(scale, force);
	}

	virtual void addScaledExplicitForce(btScalar scale, TVStack& force)
	{
		addScaledElasticForce(scale, force);
	}

	// Adds scale * (elastic forces) unless force is the energy-only scratch, and returns the elastic energy.
	btScalar addScaledElasticForce(btScalar scale, TVStack& force)
	{
		BT_PROFILE("shellElasticForce");
		evaluateGeometry();
		const bool forces = &force != &m_energyOnly;
		btScalar energy = 0;
		for (int b = 0; b < m_softBodies.size(); ++b)
		{
			const btSoftBody* body = m_softBodies[b];
			if (!simulated(body))
				continue;
			const btSoftBodyShell& shell = *body->m_shell;
			const BodyState& state = m_state[b];
			btAlignedObjectArray<btVector3> midForce;
			midForce.resize(shell.vertexCount(), btVector3(0, 0, 0));
			energy += accumulateMembraneForces(*body, state, midForce);
			for (int v = 0; v < shell.vertexCount(); ++v)
			{
				const btSoftBody::Node& top = body->m_nodes[shell.m_top[v]];
				const btSoftBody::Node& bottom = body->m_nodes[shell.m_bottom[v]];
				const btVector3 director = top.m_q - bottom.m_q;
				const btScalar length = director.length();
				const btScalar stretch = length - shell.m_thickness[v];
				const btScalar k = shell.thicknessStiffness(v);
				energy += btScalar(0.5) * k * stretch * stretch;
				if (!forces)
					continue;
				const btVector3 thickness = length > 0 ? director * (k * stretch / length) : btVector3(0, 0, 0);
				force[top.index] += (midForce[v] * btScalar(0.5) - thickness) * scale;
				force[bottom.index] += (midForce[v] * btScalar(0.5) + thickness) * scale;
			}
			for (int t = 0; t < shell.m_triangles.size(); ++t)
			{
				const btSoftBodyShell::Triangle& triangle = shell.m_triangles[t];
				const TriangleState& ts = state.triangles[t];
				if (!ts.bending)
					continue;
				btScalar moments[6];
				bendingMoments(shell, triangle, ts.tilt, moments);
				for (int r = 0; r < 6; ++r)
					energy += btScalar(0.5) * moments[r] * ts.tilt[r];
				if (!forces)
					continue;
				for (int k = 0; k < 3; ++k)
				{
					const int vertex = triangle.m_v[k];
					btVector3 top(0, 0, 0), bottom(0, 0, 0);
					for (int r = 0; r < 6; ++r)
					{
						top += ts.jTop[r][k] * moments[r];
						bottom += ts.jBottom[r][k] * moments[r];
					}
					force[body->m_nodes[shell.m_top[vertex]].index] -= top * scale;
					force[body->m_nodes[shell.m_bottom[vertex]].index] -= bottom * scale;
				}
			}
		}
		return energy;
	}

	virtual void addScaledDampingForce(btScalar scale, TVStack& force)
	{
		for (int b = 0; b < m_softBodies.size(); ++b)
		{
			const btSoftBody* body = m_softBodies[b];
			if (!simulated(body) || body->m_shell->m_dampingAlpha == 0)
				continue;
			for (int n = 0; n < body->m_nodes.size(); ++n)
			{
				const btSoftBody::Node& node = body->m_nodes[n];
				if (node.m_frozen <= 0 && node.m_im > 0)
					force[node.index] -= node.m_v / node.m_im * (scale * body->m_shell->m_dampingAlpha);
			}
		}
		addStiffnessProduct(scale, [](const btSoftBody::Node& node) { return node.m_v; }, force, true);
	}

	virtual void addScaledDampingForceDifferential(btScalar scale, const TVStack& dv, TVStack& df)
	{
		for (int b = 0; b < m_softBodies.size(); ++b)
		{
			const btSoftBody* body = m_softBodies[b];
			if (!simulated(body) || body->m_shell->m_dampingAlpha == 0)
				continue;
			for (int n = 0; n < body->m_nodes.size(); ++n)
			{
				const btSoftBody::Node& node = body->m_nodes[n];
				if (node.m_frozen <= 0 && node.m_im > 0)
					df[node.index] -= dv[node.index] / node.m_im * (scale * body->m_shell->m_dampingAlpha);
			}
		}
		addStiffnessProduct(scale, [&](const btSoftBody::Node& node) { return dv[node.index]; }, df, true);
	}

	virtual void addScaledElasticForceDifferential(btScalar scale, const TVStack& dx, TVStack& df)
	{
		addStiffnessProduct(scale, [&](const btSoftBody::Node& node) { return dx[node.index]; }, df);
	}

	virtual void buildDampingForceDifferentialDiagonal(btScalar scale, TVStack& diagA) {}

	// Diagonal 3x3 blocks of the tangent K, per node.
	void accumulateStiffnessBlocks(const btSoftBody& body, const BodyState& state, btAlignedObjectArray<btMatrix3x3>& nodeBlocks) const
	{
		const btSoftBodyShell& shell = *body.m_shell;
		const btScalar mu = shell.membraneMu(), lambda = shell.membraneLambda();
		btAlignedObjectArray<btMatrix3x3> mid;
		mid.resize(shell.vertexCount(), btMatrix3x3(0, 0, 0, 0, 0, 0, 0, 0, 0));
		for (int t = 0; t < shell.m_triangles.size(); ++t)
		{
			const btSoftBodyShell::Triangle& triangle = shell.m_triangles[t];
			const TriangleState& ts = state.triangles[t];
			if (ts.valid)
			{
				const btMatrix3x3 projector = OuterProduct(ts.r0, ts.r0) + OuterProduct(ts.r1, ts.r1);
				const btScalar weight = triangle.m_area * triangle.m_thickness;
				for (int k = 0; k < 3; ++k)
				{
					btScalar g0, g1;
					rowGradient(triangle, k, g0, g1);
					const btVector3 rg = ts.r0 * g0 + ts.r1 * g1;
					mid[triangle.m_v[k]] += (projector * (mu * (g0 * g0 + g1 * g1)) + OuterProduct(rg, rg) * (mu + lambda)) * weight;
				}
			}
			if (!ts.bending)
				continue;
			const btScalar rigidity = shell.plateRigidity(triangle.m_thickness);
			for (int k = 0; k < 3; ++k)
			{
				const int vertex = triangle.m_v[k];
				btMatrix3x3 top(0, 0, 0, 0, 0, 0, 0, 0, 0), bottom(0, 0, 0, 0, 0, 0, 0, 0, 0);
				for (int r = 0; r < 6; ++r)
				{
					btVector3 kTop(0, 0, 0), kBottom(0, 0, 0);
					for (int c = 0; c < 6; ++c)
					{
						const btScalar stiffness = triangle.bending(6 * r + c, shell.m_poissonRatio);
						kTop += ts.jTop[c][k] * stiffness;
						kBottom += ts.jBottom[c][k] * stiffness;
					}
					top += OuterProduct(ts.jTop[r][k], kTop);
					bottom += OuterProduct(ts.jBottom[r][k], kBottom);
				}
				nodeBlocks[shell.m_top[vertex]] += top * rigidity;
				nodeBlocks[shell.m_bottom[vertex]] += bottom * rigidity;
			}
		}
		for (int v = 0; v < shell.vertexCount(); ++v)
		{
			const btMatrix3x3 symmetric = (mid[v] + mid[v].transpose()) * btScalar(0.125);  // quarter of the mid block
			const btVector3 axis = (body.m_nodes[shell.m_top[v]].m_q - body.m_nodes[shell.m_bottom[v]].m_q).safeNormalize();
			const btMatrix3x3 thickness = OuterProduct(axis, axis) * shell.thicknessStiffness(v);
			nodeBlocks[shell.m_top[v]] += symmetric + thickness;
			nodeBlocks[shell.m_bottom[v]] += symmetric + thickness;
		}
	}

	virtual bool addImplicitForceDifferentialBlocks(btScalar dt, btAlignedObjectArray<btMatrix3x3>& blocks)
	{
		ensureState();
		for (int b = 0; b < m_softBodies.size(); ++b)
		{
			const btSoftBody* body = m_softBodies[b];
			if (!simulated(body))
				continue;
			const btSoftBodyShell& shell = *body->m_shell;
			btAlignedObjectArray<btMatrix3x3> nodeBlocks;
			nodeBlocks.resize(body->m_nodes.size(), btMatrix3x3(0, 0, 0, 0, 0, 0, 0, 0, 0));
			accumulateStiffnessBlocks(*body, m_state[b], nodeBlocks);
			for (int n = 0; n < body->m_nodes.size(); ++n)
			{
				const btSoftBody::Node& node = body->m_nodes[n];
				if (node.m_frozen > 0 || node.m_im <= 0)
					continue;
				blocks[node.index] += nodeBlocks[n] * (dt * dt + dt * shell.m_dampingBeta) + btMatrix3x3::getIdentity() * (dt * shell.m_dampingAlpha / node.m_im);
			}
		}
		return true;
	}

	virtual void prepareImplicitForceDifferential(btScalar dt)
	{
		evaluateGeometry();
	}

	// Thin sheets make the implicit matrix too ill-conditioned for block-Jacobi preconditioned Krylov solvers: its
	// bending, membrane and thickness stiffnesses differ by powers of the slenderness. Each shell body's matrix is
	// therefore factorized exactly (btDeformableShellForce.cpp).
	virtual void prepareDirectSolve(btScalar dt);
	virtual bool applyDirectSolve(const TVStack& x, TVStack& b);

	// Calls add(nodeA, nodeB, block) with the 3x3 blocks of the tangent K (as in addStiffnessProduct) between body nodes.
	template <typename Add>
	void assembleTangent(const btSoftBody& body, const BodyState& state, const Add& add) const
	{
		const btSoftBodyShell& shell = *body.m_shell;
		const btScalar mu = shell.membraneMu(), lambda = shell.membraneLambda();
		for (int t = 0; t < shell.m_triangles.size(); ++t)
		{
			const btSoftBodyShell::Triangle& triangle = shell.m_triangles[t];
			const TriangleState& ts = state.triangles[t];
			if (ts.valid)
			{
				// Membrane on the mid-surface, which moves with the mean of the top and bottom node.
				btScalar g0[3], g1[3];
				for (int k = 0; k < 3; ++k)
					rowGradient(triangle, k, g0[k], g1[k]);
				const btScalar weight = triangle.m_area * triangle.m_thickness * btScalar(0.25);
				for (int l = 0; l < 3; ++l)
				{
					btVector3 columns[3][3];  // [k][j]: force on corner k for a unit displacement of corner l along j
					for (int j = 0; j < 3; ++j)
					{
						btVector3 unit(0, 0, 0);
						unit[j] = 1;
						const btVector3 f0 = unit * g0[l], f1 = unit * g1[l];
						const btScalar m00 = ts.r0.dot(f0), m11 = ts.r1.dot(f1), m01 = btScalar(0.5) * (ts.r0.dot(f1) + ts.r1.dot(f0));
						const btScalar trace = m00 + m11;
						const btScalar s00 = 2 * mu * m00 + lambda * trace, s11 = 2 * mu * m11 + lambda * trace, s01 = 2 * mu * m01;
						const btVector3 p0 = ts.r0 * s00 + ts.r1 * s01, p1 = ts.r0 * s01 + ts.r1 * s11;
						for (int k = 0; k < 3; ++k)
							columns[k][j] = (p0 * g0[k] + p1 * g1[k]) * weight;
					}
					for (int k = 0; k < 3; ++k)
					{
						const btMatrix3x3 block(columns[k][0].x(), columns[k][1].x(), columns[k][2].x(),
												columns[k][0].y(), columns[k][1].y(), columns[k][2].y(),
												columns[k][0].z(), columns[k][1].z(), columns[k][2].z());
						const int a[2] = {shell.m_top[triangle.m_v[k]], shell.m_bottom[triangle.m_v[k]]};
						const int c[2] = {shell.m_top[triangle.m_v[l]], shell.m_bottom[triangle.m_v[l]]};
						for (int i = 0; i < 2; ++i)
							for (int j = 0; j < 2; ++j)
								add(a[i], c[j], block);
					}
				}
			}
			if (!ts.bending)
				continue;
			const btScalar rigidity = shell.plateRigidity(triangle.m_thickness);
			btScalar stiffness[36];
			for (int i = 0; i < 36; ++i)
				stiffness[i] = triangle.bending(i, shell.m_poissonRatio) * rigidity;
			for (int k = 0; k < 3; ++k)
				for (int l = 0; l < 3; ++l)
				{
					const btVector3(*jk[2])[3] = {ts.jTop, ts.jBottom};
					const btVector3(*jl[2])[3] = {ts.jTop, ts.jBottom};
					const int a[2] = {shell.m_top[triangle.m_v[k]], shell.m_bottom[triangle.m_v[k]]};
					const int c[2] = {shell.m_top[triangle.m_v[l]], shell.m_bottom[triangle.m_v[l]]};
					for (int i = 0; i < 2; ++i)
						for (int j = 0; j < 2; ++j)
						{
							btMatrix3x3 block(0, 0, 0, 0, 0, 0, 0, 0, 0);
							for (int r = 0; r < 6; ++r)
							{
								btVector3 weighted(0, 0, 0);
								for (int q = 0; q < 6; ++q)
									weighted += jl[j][q][l] * stiffness[6 * r + q];
								block += OuterProduct(jk[i][r][k], weighted);
							}
							add(a[i], c[j], block);
						}
				}
		}
		for (int v = 0; v < shell.vertexCount(); ++v)
		{
			const btVector3 axis = (body.m_nodes[shell.m_top[v]].m_q - body.m_nodes[shell.m_bottom[v]].m_q).safeNormalize();
			const btMatrix3x3 thickness = OuterProduct(axis, axis) * shell.thicknessStiffness(v);
			add(shell.m_top[v], shell.m_top[v], thickness);
			add(shell.m_bottom[v], shell.m_bottom[v], thickness);
			add(shell.m_top[v], shell.m_bottom[v], thickness * btScalar(-1));
			add(shell.m_bottom[v], shell.m_top[v], thickness * btScalar(-1));
		}
	}

	virtual void addScaledHessian(btScalar scale)
	{
		ensureState();
		for (int b = 0; b < m_softBodies.size(); ++b)
		{
			btSoftBody* body = m_softBodies[b];
			if (!simulated(body))
				continue;
			const btSoftBodyShell& shell = *body->m_shell;
			btAlignedObjectArray<btMatrix3x3> nodeBlocks;
			nodeBlocks.resize(body->m_nodes.size(), btMatrix3x3(0, 0, 0, 0, 0, 0, 0, 0, 0));
			accumulateStiffnessBlocks(*body, m_state[b], nodeBlocks);
			for (int n = 0; n < body->m_nodes.size(); ++n)
			{
				btSoftBody::Node& node = body->m_nodes[n];
				node.m_effectiveMass += nodeBlocks[n] * (scale * (scale + shell.m_dampingBeta));
				if (node.m_frozen <= 0 && node.m_im > 0)
					node.m_effectiveMass += btMatrix3x3::getIdentity() * (scale * shell.m_dampingAlpha / node.m_im);
			}
		}
	}

	virtual double totalElasticEnergy(btScalar dt)
	{
		return addScaledElasticForce(0, m_energyOnly);
	}

	virtual double totalDampingEnergy(btScalar dt)
	{
		int size = 0;
		for (int b = 0; b < m_softBodies.size(); ++b)
			for (int n = 0; n < m_softBodies[b]->m_nodes.size(); ++n)
				size = btMax(size, m_softBodies[b]->m_nodes[n].index + 1);
		TVStack damping;
		damping.resize(size, btVector3(0, 0, 0));
		addScaledDampingForce(0.5, damping);
		double energy = 0;
		for (int b = 0; b < m_softBodies.size(); ++b)
		{
			const btSoftBody* body = m_softBodies[b];
			if (!simulated(body))
				continue;
			for (int n = 0; n < body->m_nodes.size(); ++n)
				energy -= damping[body->m_nodes[n].index].dot(body->m_nodes[n].m_v) / dt;
		}
		return energy;
	}

private:
	TVStack m_energyOnly;
	struct DirectSolver;
	btAlignedObjectArray<DirectSolver*> m_directSolvers;

	btDeformableShellForce(const btDeformableShellForce&);
	btDeformableShellForce& operator=(const btDeformableShellForce&);
};

#endif  // BT_DEFORMABLE_SHELL_FORCE_H
