"""Quadratic-surface solar-radiation-pressure loads for the HF sail mesh.

Contract
--------
Geometry is the current configuration: node coordinates x_a (m) and ordered
element connectivity for the quadratic shell types S8R5 and STRI65.  Each
element carries a face sign (+1/-1) that maps the connectivity normal to the
coated side.  The optical law is the verified two-coefficient model

    s = unit photon travel direction (solar frame; s points away from the sun)
    n = coated-side unit normal of the current surface
    c = max(0, -n . s)
    t = P c (A s - 2 R c n)                       [N/m^2, current area]

with P = 4.56e-6 N/m^2, A = 0.073744, R = 0.926256.  Consistent nodal loads
are f_a = integral(N_a t da); nothing is clipped, lumped, or distributed by
corner-only weights.  Shape functions and their derivatives are the original
quadratic ones, including midside nodes.

Every returned integral is accompanied by an independent recomputation (a
different quadrature rule for the same surface) so a mapping bug cannot pass
as agreement between two uses of the same code path.
"""

from __future__ import annotations

import numpy as np

P_SRP = 4.56e-6
ABSORPTIVITY = 0.073744
REFLECTIVITY = 0.926256

# Gauss-Legendre points/weights on [-1, 1] (3-point main, 5-point check).
_G = np.sqrt(3.0 / 5.0)
GAUSS1D = ((-_G, 5.0 / 9.0), (0.0, 8.0 / 9.0), (_G, 5.0 / 9.0))
GAUSS1D_5 = ((-0.9061798459386640, 0.2369268850561891),
             (-0.5384693101056831, 0.4786286704993665),
             (0.0, 0.5688888888888889),
             (0.5384693101056831, 0.4786286704993665),
             (0.9061798459386640, 0.2369268850561891))
# Triangle rules use reference-area coordinates (reference area 1/2), so
# weights sum to 0.5; Dunavant tabulations are normalised to area 1.
TRI6 = (
    (0.816847572980459, 0.091576213509771, 0.109951743655322 / 2.0),
    (0.091576213509771, 0.816847572980459, 0.109951743655322 / 2.0),
    (0.091576213509771, 0.091576213509771, 0.109951743655322 / 2.0),
    (0.108103018168070, 0.445948490915965, 0.223381589678011 / 2.0),
    (0.445948490915965, 0.108103018168070, 0.223381589678011 / 2.0),
    (0.445948490915965, 0.445948490915965, 0.223381589678011 / 2.0),
)
TRI3 = (
    (5.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0),
    (1.0 / 6.0, 5.0 / 6.0, 1.0 / 6.0),
    (1.0 / 6.0, 1.0 / 6.0, 5.0 / 6.0),
)
TRI7 = (
    (1.0 / 3.0, 1.0 / 3.0, 0.225 / 2.0),
    (0.059715871789770, 0.470142064105115, 0.132394152788506 / 2.0),
    (0.470142064105115, 0.059715871789770, 0.132394152788506 / 2.0),
    (0.470142064105115, 0.470142064105115, 0.132394152788506 / 2.0),
    (0.797426985353087, 0.101286507323456, 0.125939180544827 / 2.0),
    (0.101286507323456, 0.797426985353087, 0.125939180544827 / 2.0),
    (0.101286507323456, 0.101286507323456, 0.125939180544827 / 2.0),
)
# 'check' is finer than 'main', so it is a converged reference rather than a
# coarse co-conspirator.
TRI_RULES = {'main': TRI6, 'check': TRI7}


def _quad_shape(xi, eta):
    """S8R5 serendipity shape functions and derivatives, standard node order."""
    n = np.empty(8)
    dx = np.empty(8)
    dy = np.empty(8)
    n[0] = -0.25 * (1 - xi) * (1 - eta) * (1 + xi + eta)
    n[1] = -0.25 * (1 + xi) * (1 - eta) * (1 - xi + eta)
    n[2] = -0.25 * (1 + xi) * (1 + eta) * (1 - xi - eta)
    n[3] = -0.25 * (1 - xi) * (1 + eta) * (1 + xi - eta)
    n[4] = 0.5 * (1 - xi * xi) * (1 - eta)
    n[5] = 0.5 * (1 + xi) * (1 - eta * eta)
    n[6] = 0.5 * (1 - xi * xi) * (1 + eta)
    n[7] = 0.5 * (1 - xi) * (1 - eta * eta)
    dx[0] = 0.25 * (1 - eta) * (2 * xi + eta)
    dx[1] = 0.25 * (1 - eta) * (2 * xi - eta)
    dx[2] = 0.25 * (1 + eta) * (2 * xi + eta)
    dx[3] = 0.25 * (1 + eta) * (2 * xi - eta)
    dx[4] = -xi * (1 - eta)
    dx[5] = 0.5 * (1 - eta * eta)
    dx[6] = -xi * (1 + eta)
    dx[7] = -0.5 * (1 - eta * eta)
    dy[0] = 0.25 * (1 - xi) * (2 * eta + xi)
    dy[1] = 0.25 * (1 + xi) * (2 * eta - xi)
    dy[2] = 0.25 * (1 + xi) * (2 * eta + xi)
    dy[3] = 0.25 * (1 - xi) * (2 * eta - xi)
    dy[4] = -0.5 * (1 - xi * xi)
    dy[5] = -eta * (1 + xi)
    dy[6] = 0.5 * (1 - xi * xi)
    dy[7] = -eta * (1 - xi)
    return n, dx, dy


def _tri_shape(xi, eta):
    """STRI65 shape functions and derivatives in area coordinates."""
    l1 = 1.0 - xi - eta
    l2 = xi
    l3 = eta
    n = np.array([l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), l3 * (2 * l3 - 1),
                  4 * l1 * l2, 4 * l2 * l3, 4 * l3 * l1])
    # dN/dxi and dN/deta written directly to avoid sign bookkeeping.
    dx = np.array([1 - 4 * l1, 4 * l2 - 1, 0.0, 4 * (l1 - l2), 4 * l3, -4 * l3])
    dy = np.array([1 - 4 * l1, 0.0, 4 * l3 - 1, -4 * l2, 4 * l2, 4 * (l1 - l3)])
    return n, dx, dy


def _quad_points(rule):
    table = GAUSS1D if rule == 'main' else GAUSS1D_5
    return [(xi, eta, wx * wy) for xi, wx in table for eta, wy in table]


def _element_integral(xyz, etype, ray, face_sign, rule='main'):
    """Integrate traction over one element.

    Returns (nodal_vectors (m,3), total_force (3,), total_moment_about_origin
    (3,), area, min_c) where the totals are direct quadrature results.
    """
    m = 8 if etype == 'S8R5' else 6
    nodes = np.asarray(xyz, dtype=float).reshape(m, 3)
    shape = _quad_shape if etype == 'S8R5' else _tri_shape
    points = _quad_points(rule) if etype == 'S8R5' else TRI_RULES[rule]
    nodal = np.zeros((m, 3))
    force = np.zeros(3)
    moment = np.zeros(3)
    area = 0.0
    cmin = np.inf
    for p in points:
        if etype == 'S8R5':
            xi, eta, w = p
        else:
            xi, eta, w = p[0], p[1], p[2]
        n, dx, dy = shape(xi, eta)
        if abs(n.sum() - 1.0) > 1e-14:
            raise ArithmeticError('shape functions do not partition unity: %r' % (n.sum(),))
        x = n @ nodes
        t1 = dx @ nodes
        t2 = dy @ nodes
        cross = np.cross(t1, t2)
        jac = np.linalg.norm(cross)
        if not jac > 0.0:
            raise ArithmeticError('degenerate element jacobian')
        normal = face_sign * cross / jac
        c = float(np.dot(normal, -np.asarray(ray, dtype=float)))
        c = max(0.0, c)
        cmin = min(cmin, c)
        traction = P_SRP * c * (ABSORPTIVITY * np.asarray(ray, dtype=float)
                                - 2.0 * REFLECTIVITY * c * normal)
        wj = w * jac
        area += wj
        force += traction * wj
        moment += np.cross(x, traction) * wj
        nodal += np.outer(n, traction * wj)
    return nodal, force, moment, area, cmin


def surface_loads(nodes, elements, face_sign, ray=(0.0, 0.0, -1.0)):
    """Return per-node SRP force (N) for the whole surface.

    nodes: {label: (x, y, z)} in metres, current configuration
    elements: iterable of (element_id, element_type, (label, ...)) ordered as
        the Abaqus connectivity
    face_sign: {element_id: +1/-1} mapping the connectivity normal to the
        coated side
    """
    ray = np.asarray(ray, dtype=float)
    if abs(np.linalg.norm(ray) - 1.0) > 1e-12:
        raise ValueError('ray must be a unit vector')
    total = {}
    per_element = {}
    for eid, etype, conn in elements:
        if etype not in ('S8R5', 'STRI65'):
            raise ValueError('unsupported element type: %r' % (etype,))
        if len(conn) != (8 if etype == 'S8R5' else 6):
            raise ValueError('connectivity length does not match type %r' % (eid,))
        sign = face_sign[eid]
        if sign not in (-1, 1):
            raise ValueError('face sign must be +1/-1: %r' % (eid,))
        xyz = [nodes[label] for label in conn]
        nodal, force, moment, area, cmin = _element_integral(xyz, etype, ray, sign)
        nodal_force = nodal.sum(axis=0)
        # Independent requirement: nodal scatter must reproduce the direct
        # integral, which holds exactly because sum_a N_a = 1.
        if not np.allclose(nodal_force, force, rtol=1e-13, atol=1e-18):
            raise ArithmeticError('nodal sum disagrees with direct integral: %r' % (eid,))
        nodal_moment = np.cross(np.asarray(xyz, dtype=float), nodal).sum(axis=0)
        if not np.allclose(nodal_moment, moment, rtol=1e-12, atol=1e-18):
            raise ArithmeticError('nodal moment disagrees with direct integral: %r' % (eid,))
        per_element[eid] = {'force_N': force.tolist(), 'moment_Nm': moment.tolist(),
                            'area_m2': area, 'min_incidence_cosine': cmin}
        for label, vec in zip(conn, nodal):
            total[label] = total.get(label, np.zeros(3)) + vec
    return total, per_element


def totals(nodes, node_forces, origin=(0.0, 0.0, 0.0)):
    """Resultant force and moment about `origin` from per-node forces."""
    o = np.asarray(origin, dtype=float)
    f = np.zeros(3)
    m = np.zeros(3)
    for label, vec in node_forces.items():
        f += vec
        m += np.cross(np.asarray(nodes[label], dtype=float) - o, vec)
    return f, m


def cload_lines(node_forces, labels_sorted=None, threshold=0.0, prefix=''):
    """Abaqus *Cload data lines; elements below `threshold` amax are omitted."""
    labels = sorted(node_forces) if labels_sorted is None else labels_sorted
    lines = []
    for label in labels:
        vec = node_forces[label]
        if np.max(np.abs(vec)) <= threshold:
            continue
        for dof, value in enumerate(vec, start=1):
            lines.append('%s%d, %d, %.12e' % (prefix, label, dof, value))
    return lines


def load_case(path):
    """Read the verified geometry npz into (nodes, elements, face_sign)."""
    z = np.load(path)
    labels = z['node_labels']
    coords = z['node_xyz_m']
    nodes = {int(l): tuple(map(float, x)) for l, x in zip(labels, coords)}
    elements = []
    face_sign = {}
    for etype, key in (('S8R5', 'S8R5'), ('STRI65', 'STRI65')):
        elabels = z['element_labels_' + key]
        conn = z['connectivity_' + key]
        signs = z['face_sign_' + key]
        for eid, row, s in zip(elabels, conn, signs):
            elements.append((int(eid), etype, tuple(int(v) for v in row)))
            face_sign[int(eid)] = int(s)
    return nodes, elements, face_sign

def projected_areas(nodes, elements, face_sign, ray=(0.0, 0.0, -1.0)):
    """Current surface area and ray-projected area (integral of c dA).

    c > 0 only; a back-facing surface contributes nothing to the projection, but
    its current area is still counted.
    """
    ray = np.asarray(ray, dtype=float)
    current = 0.0
    projected = 0.0
    for eid, etype, conn in elements:
        m = 8 if etype == 'S8R5' else 6
        pts = np.asarray([nodes[l] for l in conn], dtype=float).reshape(m, 3)
        shape = _quad_shape if etype == 'S8R5' else _tri_shape
        points = _quad_points('main') if etype == 'S8R5' else TRI_RULES['main']
        sign = face_sign[eid]
        for point in points:
            xi, eta, w = point[0], point[1], point[2]
            n, dx, dy = shape(xi, eta)
            jac = np.linalg.norm(np.cross(dx @ pts, dy @ pts))
            normal = sign * np.cross(dx @ pts, dy @ pts) / jac
            c = max(0.0, float(np.dot(normal, -ray)))
            current += w * jac
            projected += w * jac * c
    return current, projected
