#ifndef BT_DEFORMABLE_SOFT_LINK_H
#define BT_DEFORMABLE_SOFT_LINK_H

#include "btSoftBody.h"

// Rigid (zero compliance) link between a node of soft body A and a sim vertex of soft body B. Node A tracks a point
// embedded in a tetrahedron of B incident to that vertex, so the creation offset follows B's rotation and deformation.
// The constraint sum(weight * x) = offset is linear in the node positions, so a zero relative velocity cannot drift.
struct btDeformableSoftLink
{
	btSoftBody* bodyA;
	int nodeA;
	btSoftBody* bodyB;
	int nodeB;
	int tetraB;            // -1 when nodeB has no usable tetrahedron; offset then stays fixed in world space.
	btScalar weightsB[4];  // Over tetraB's nodes; extrapolating (negative) when node A lies outside every incident tetrahedron.
	btVector3 offset;      // Constant remainder added to the B endpoint, in scene units.
	int userIndex;

	bool valid() const
	{
		return bodyA && bodyB && nodeA >= 0 && nodeA < bodyA->m_nodes.size() && nodeB >= 0 && nodeB < bodyB->m_nodes.size() &&
			tetraB < bodyB->m_tetras.size();
	}

	// Signed terms of the constraint: node A with +1, then B's endpoint nodes with negated weights (they sum to zero).
	// Term 0 belongs to body A, the others to body B.
	int terms(btSoftBody::Node* nodes[5], btScalar weights[5]) const
	{
		nodes[0] = &bodyA->m_nodes[nodeA];
		weights[0] = 1;
		if (tetraB < 0)
		{
			nodes[1] = &bodyB->m_nodes[nodeB];
			weights[1] = -1;
			return 2;
		}
		const btSoftBody::Tetra& tetra = bodyB->m_tetras[tetraB];
		for (int j = 0; j < 4; ++j)
		{
			nodes[1 + j] = tetra.m_n[j];
			weights[1 + j] = -weightsB[j];
		}
		return 5;
	}

	// Positional violation at the current node positions.
	btVector3 error() const
	{
		btSoftBody::Node* nodes[5];
		btScalar weights[5];
		const int count = terms(nodes, weights);
		btVector3 result = -offset;
		for (int k = 0; k < count; ++k) result += nodes[k]->m_x * weights[k];
		return result;
	}
};

#endif  // BT_DEFORMABLE_SOFT_LINK_H
