#ifndef BT_SOFT_BODY_SHELL_H
#define BT_SOFT_BODY_SHELL_H

#include "btSoftBody.h"

// Thin shell (sheet) discretization embedded in a prism layer of soft body nodes.
// Each mid-surface vertex v owns a top and a bottom node: the mid-surface point is m_v = (x_top + x_bottom) / 2 and
// the director d_v = (x_top - x_bottom) / t_v carries the rotation of the cross-section.
// Membrane: corotated constant-strain triangles (plane stress).
// Bending: corotated Discrete Kirchhoff Triangles (Batoz, Bathe & Ho 1980). In the frame of the deformed flat
// triangle, the in-plane tilts of the corner directors are the plate rotations; Kirchhoff constraints at the edge
// midpoints make the rotation field quadratic, so constant curvatures are exact on any mesh.
// Thickness: a stiff spring keeps |x_top - x_bottom| at t_v.
struct btSoftBodyShell
{
	struct Triangle
	{
		int m_v[3];
		btScalar m_invRest[4];  // row-major inverse of the 2D rest edge matrix; rows are the node 1 and node 2 gradients
		btScalar m_area;
		btScalar m_thickness;
		btScalar m_restTilt[6];  // corner director tilts (e1, e2 components) at rest
		// DKT stiffness over the corner tilts per unit plate rigidity D, row-major, symmetric: m_bending[0] + nu m_bending[1],
		// so a material change needs no new rest state.
		btScalar m_bending[2][36];
		bool m_valid;

		btScalar bending(int index, btScalar nu) const { return m_bending[0][index] + nu * m_bending[1][index]; }
	};

	btAlignedObjectArray<int> m_top, m_bottom;
	btAlignedObjectArray<btScalar> m_thickness;
	btAlignedObjectArray<btScalar> m_vertexArea;
	btAlignedObjectArray<Triangle> m_triangles;
	btScalar m_youngsModulus = 1;
	btScalar m_poissonRatio = 0.3;
	btScalar m_dampingAlpha = 0;
	btScalar m_dampingBeta = 0;
	int m_invalidTriangles = 0;

	int vertexCount() const { return m_top.size(); }

	btScalar membraneMu() const { return m_youngsModulus / (2 * (1 + m_poissonRatio)); }
	btScalar membraneLambda() const { return m_youngsModulus * m_poissonRatio / (1 - m_poissonRatio * m_poissonRatio); }
	btScalar plateRigidity(btScalar thickness) const
	{
		return m_youngsModulus * thickness * thickness * thickness / (12 * (1 - m_poissonRatio * m_poissonRatio));
	}
	// Through-thickness stiffness E A / t of the vertex's share of the sheet.
	btScalar thicknessStiffness(int v) const
	{
		return m_thickness[v] > 0 ? m_youngsModulus * m_vertexArea[v] / m_thickness[v] : 0;
	}

	// Triangles are counter-clockwise around the top side. Returns false on invalid input.
	bool setTopology(const btAlignedObjectArray<int>& top, const btAlignedObjectArray<int>& bottom, const btAlignedObjectArray<int>& triangles)
	{
		const int vertices = top.size();
		if (bottom.size() != vertices || triangles.size() % 3 != 0)
			return false;
		for (int i = 0; i < triangles.size(); ++i)
			if (triangles[i] < 0 || triangles[i] >= vertices)
				return false;
		m_top = top;
		m_bottom = bottom;
		m_thickness.resize(vertices, 0);
		m_triangles.resize(triangles.size() / 3);
		for (int t = 0; t < m_triangles.size(); ++t)
			for (int k = 0; k < 3; ++k)
				m_triangles[t].m_v[k] = triangles[3 * t + k];
		return true;
	}

	// Orthonormal frame of the triangle (x0, x1, x2): e1 along x1 - x0, n the normal, e2 = n x e1.
	static bool frame(const btVector3& x0, const btVector3& x1, const btVector3& x2, btVector3& e1, btVector3& e2, btVector3& n)
	{
		const btVector3 u = x1 - x0;
		const btVector3 c = u.cross(x2 - x0);
		const btScalar lu = u.length(), lc = c.length();
		if (!(lu > 0) || !(lc > btScalar(1e-12) * u.length2()))
			return false;
		e1 = u / lu;
		n = c / lc;
		e2 = n.cross(e1);
		return true;
	}

	// DKT bending stiffness of a triangle with corners p[3] (counter-clockwise, 2D) over the corner rotations
	// (beta_x, beta_y) per corner, per unit plate rigidity: K = sum_g w_g B_g^T C B_g, exact with 3 Gauss points.
	static bool dktStiffness(const btScalar p[3][2], btScalar nu, btScalar stiffness[36])
	{
		const btScalar area2 = (p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) - (p[2][0] - p[0][0]) * (p[1][1] - p[0][1]);
		if (!(area2 > 0))
			return false;
		btScalar gradL[3][2];
		for (int i = 0; i < 3; ++i)
		{
			const int j = (i + 1) % 3, k = (i + 2) % 3;
			gradL[i][0] = (p[j][1] - p[k][1]) / area2;
			gradL[i][1] = (p[k][0] - p[j][0]) / area2;
		}
		// Mid-side rotation of edge k (corners k, k + 1) per unit corner rotation: the tangential part follows the
		// cubic edge deflection (w = 0 at the corners), -1/4 of the corner sum; the normal part is linear, 1/2.
		btScalar mid[3][2][2];
		for (int k = 0; k < 3; ++k)
		{
			const int j = (k + 1) % 3;
			btScalar s[2] = {p[j][0] - p[k][0], p[j][1] - p[k][1]};
			const btScalar length = btSqrt(s[0] * s[0] + s[1] * s[1]);
			s[0] /= length;
			s[1] /= length;
			const btScalar m[2] = {-s[1], s[0]};
			for (int a = 0; a < 2; ++a)
				for (int b = 0; b < 2; ++b)
					mid[k][a][b] = btScalar(-0.25) * s[a] * s[b] + btScalar(0.5) * m[a] * m[b];
		}
		const btScalar C[3][3] = {{1, nu, 0}, {nu, 1, 0}, {0, 0, (1 - nu) / 2}};
		for (int i = 0; i < 36; ++i)
			stiffness[i] = 0;
		for (int g = 0; g < 3; ++g)
		{
			btScalar L[3] = {btScalar(1) / 6, btScalar(1) / 6, btScalar(1) / 6};
			L[g] = btScalar(2) / 3;
			btScalar B[3][6];
			for (int column = 0; column < 6; ++column)
			{
				const int corner = column / 2, component = column % 2;
				// grad[a][b] = d beta_a / d x_b
				btScalar grad[2][2] = {{0, 0}, {0, 0}};
				for (int b = 0; b < 2; ++b)
					grad[component][b] += (4 * L[corner] - 1) * gradL[corner][b];
				for (int k = 0; k < 3; ++k)
				{
					const int j = (k + 1) % 3;
					if (corner != k && corner != j)
						continue;
					for (int b = 0; b < 2; ++b)
					{
						const btScalar dN = 4 * (L[k] * gradL[j][b] + L[j] * gradL[k][b]);
						for (int a = 0; a < 2; ++a)
							grad[a][b] += mid[k][a][component] * dN;
					}
				}
				B[0][column] = grad[0][0];
				B[1][column] = grad[1][1];
				B[2][column] = grad[0][1] + grad[1][0];
			}
			const btScalar weight = area2 / 6;
			for (int r = 0; r < 6; ++r)
				for (int c = 0; c < 6; ++c)
				{
					btScalar sum = 0;
					for (int a = 0; a < 3; ++a)
						for (int b = 0; b < 3; ++b)
							sum += B[a][r] * C[a][b] * B[b][c];
					stiffness[6 * r + c] += weight * sum;
				}
		}
		return true;
	}

	// Rest data from the node positions m_x, the thickness included; invariant to rigid motion. Call again after scaling.
	void initializeRest(const btSoftBody& body)
	{
		btAlignedObjectArray<btVector3> mid, director;
		mid.resize(vertexCount());
		director.resize(vertexCount());
		for (int v = 0; v < vertexCount(); ++v)
		{
			const btVector3& top = body.m_nodes[m_top[v]].m_x;
			const btVector3& bottom = body.m_nodes[m_bottom[v]].m_x;
			mid[v] = (top + bottom) * btScalar(0.5);
			m_thickness[v] = (top - bottom).length();
			director[v] = m_thickness[v] > 0 ? (top - bottom) / m_thickness[v] : btVector3(0, 0, 0);
		}
		initializeRest(mid, director);
	}

	void initializeRest(const btAlignedObjectArray<btVector3>& mid, const btAlignedObjectArray<btVector3>& director)
	{
		m_vertexArea.resize(vertexCount());
		for (int v = 0; v < vertexCount(); ++v)
			m_vertexArea[v] = 0;
		m_invalidTriangles = 0;
		for (int t = 0; t < m_triangles.size(); ++t)
		{
			Triangle& triangle = m_triangles[t];
			const btVector3& p0 = mid[triangle.m_v[0]];
			const btVector3& p1 = mid[triangle.m_v[1]];
			const btVector3& p2 = mid[triangle.m_v[2]];
			triangle.m_area = (p1 - p0).cross(p2 - p0).length() * btScalar(0.5);
			triangle.m_thickness = (m_thickness[triangle.m_v[0]] + m_thickness[triangle.m_v[1]] + m_thickness[triangle.m_v[2]]) / 3;
			triangle.m_valid = false;
			for (int i = 0; i < 4; ++i)
				triangle.m_invRest[i] = 0;
			for (int i = 0; i < 6; ++i)
				triangle.m_restTilt[i] = 0;
			for (int i = 0; i < 36; ++i)
				triangle.m_bending[0][i] = triangle.m_bending[1][i] = 0;
			btVector3 e1, e2, n;
			if (!frame(p0, p1, p2, e1, e2, n))
			{
				++m_invalidTriangles;
				continue;
			}
			// The stiffness is linear in nu.
			const btScalar corners[3][2] = {{0, 0}, {(p1 - p0).dot(e1), 0}, {(p2 - p0).dot(e1), (p2 - p0).dot(e2)}};
			btScalar withUnitNu[36];
			if (!dktStiffness(corners, 0, triangle.m_bending[0]) || !dktStiffness(corners, 1, withUnitNu))
			{
				++m_invalidTriangles;
				continue;
			}
			for (int i = 0; i < 36; ++i)
				triangle.m_bending[1][i] = withUnitNu[i] - triangle.m_bending[0][i];
			for (int k = 0; k < 3; ++k)
			{
				m_vertexArea[triangle.m_v[k]] += triangle.m_area / 3;
				triangle.m_restTilt[2 * k] = director[triangle.m_v[k]].dot(e1);
				triangle.m_restTilt[2 * k + 1] = director[triangle.m_v[k]].dot(e2);
			}
			// Rest edge matrix columns are (p1 - p0) and (p2 - p0) in the (e1, e2) frame.
			const btScalar a = corners[1][0], b = corners[2][0], c = corners[1][1], d = corners[2][1];
			const btScalar det = a * d - b * c;
			triangle.m_invRest[0] = d / det;
			triangle.m_invRest[1] = -b / det;
			triangle.m_invRest[2] = -c / det;
			triangle.m_invRest[3] = a / det;
			triangle.m_valid = true;
		}
	}
};

#endif  // BT_SOFT_BODY_SHELL_H
