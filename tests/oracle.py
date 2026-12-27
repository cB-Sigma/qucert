"""A floating-point reference for the tests: unitaries and the distances of section 8, computed with
numpy from the gate lists of a certificate.  It shares nothing with qucert and is only an oracle:
"if qucert says valid, the claim is true to within float accuracy"."""

import math
from fractions import Fraction

import numpy as np


def angle_value(a) -> float:
    if isinstance(a, dict):
        return float(Fraction(int(a["rad"][0]), int(a["rad"][1])))
    return math.pi * int(a[0]) / 2 ** a[1]


def matrix(name, angles):
    i = 1j
    c = math.cos(angles[0] / 2) if angles else 0
    s = math.sin(angles[0] / 2) if angles else 0
    e = np.exp
    table = {
        "x": [[0, 1], [1, 0]], "y": [[0, -i], [i, 0]], "z": [[1, 0], [0, -1]],
        "h": [[2**-0.5, 2**-0.5], [2**-0.5, -(2**-0.5)]],
        "s": [[1, 0], [0, i]], "sdg": [[1, 0], [0, -i]],
        "t": [[1, 0], [0, e(i * math.pi / 4)]], "tdg": [[1, 0], [0, e(-i * math.pi / 4)]],
        "sx": [[(1 + i) / 2, (1 - i) / 2], [(1 - i) / 2, (1 + i) / 2]],
        "sxdg": [[(1 - i) / 2, (1 + i) / 2], [(1 + i) / 2, (1 - i) / 2]],
        "swap": [[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]],
        "iswap": [[1, 0, 0, 0], [0, 0, i, 0], [0, i, 0, 0], [0, 0, 0, 1]],
    }  # fmt: skip
    if name in table:
        return np.array(table[name], dtype=complex)
    if name == "p":
        return np.diag([1, e(i * angles[0])])
    if name == "gphase":
        return np.array([[e(i * angles[0])]])
    if name == "rz":
        return np.diag([e(-i * angles[0] / 2), e(i * angles[0] / 2)])
    if name == "rzz":
        m, p = e(-i * angles[0] / 2), e(i * angles[0] / 2)
        return np.diag([m, p, p, m])
    if name == "rx":
        return np.array([[c, -i * s], [-i * s, c]])
    if name == "ry":
        return np.array([[c, -s], [s, c]], dtype=complex)
    if name == "r":
        phi = angles[1]
        return np.array([[c, -i * e(-i * phi) * s], [-i * e(i * phi) * s, c]])
    if name == "u":
        phi, lam = angles[1], angles[2]
        return np.array([[c, -e(i * lam) * s], [e(i * phi) * s, e(i * (phi + lam)) * c]])
    raise KeyError(name)


def unitary(circuit: dict) -> np.ndarray:
    n = circuit["num_qubits"]
    size = 2**n
    U = np.eye(size, dtype=complex)
    for gate in circuit["gates"]:
        M = matrix(gate["g"], [angle_value(a) for a in gate.get("a", [])])
        targets, controls = gate["q"], gate.get("c", [])
        G = np.zeros((size, size), dtype=complex)
        for col in range(size):
            if any((col >> q) & 1 != v for q, v in controls):
                G[col, col] = 1
                continue
            t_in = sum(((col >> q) & 1) << j for j, q in enumerate(targets))
            rest = col & ~sum(1 << q for q in targets)
            for t_out in range(2 ** len(targets)):
                row = rest | sum(((t_out >> j) & 1) << q for j, q in enumerate(targets))
                G[row, col] = M[t_out, t_in]
        U = G @ U
    return U


def equivalence_distance(cert: dict):
    """The distance of section 8.2 (None for `measured` unless the rows are proportional: then 0)."""
    claim = cert["claim"]
    Ua, Ub = unitary(cert["circuits"][claim["a"]]), unitary(cert["circuits"][claim["b"]])
    if claim["compare"] == "measured":
        V = Ub * Ua.conj()
        rows = np.abs(V.sum(axis=1))
        return 0.0 if np.allclose(rows, 1, atol=1e-9) else None
    if not claim["up_to_global_phase"]:
        return float(np.linalg.norm(Ub - Ua, 2))
    phases = np.sort(np.angle(np.linalg.eigvals(Ua.conj().T @ Ub)))
    gaps = np.diff(np.concatenate([phases, [phases[0] + 2 * math.pi]]))
    arc = 2 * math.pi - gaps.max()  # the smallest arc that holds every eigenphase
    return 2 * math.sin(arc / 4)


def state_distances(cert: dict):
    """(leak, D) of section 8.1; D is None where the criterion bounds a distance it does not compute."""
    claim = cert["claim"]
    psi = unitary(cert["circuits"][claim["circuit"]])[:, 0]
    n, qubits = claim["logical_qubits"], claim["qubits"]
    k = len(qubits)
    a = psi[: 2**n]
    leak = float(np.linalg.norm(psi[2**n :]))
    others = [q for q in range(n) if q not in qubits]
    A = np.zeros((2**k, 2 ** (n - k)), dtype=complex)  # a[y, r]
    for x in range(2**n):
        y = sum(((x >> q) & 1) << j for j, q in enumerate(qubits))
        r = sum(((x >> q) & 1) << j for j, q in enumerate(others))
        A[y, r] = a[x]
    target = claim["target"]
    if target["kind"] == "probabilities":
        q = np.zeros(2**k)
        for x, (num, den) in target["entries"]:
            q[int(x)] = int(num) / int(den)
        return leak, float(0.5 * np.abs((np.abs(A) ** 2).sum(axis=1) - q).sum())
    t = unitary(cert["circuits"][target["circuit"]])[:, 0][: 2**k]
    t = t / np.linalg.norm(t)
    if k < n:
        rho = A @ A.conj().T
        return leak, float(0.5 * np.abs(np.linalg.eigvalsh(rho - np.outer(t, t.conj()))).sum())
    overlap = np.vdot(t, A[:, 0])
    if claim["up_to_global_phase"]:
        return leak, float(math.sqrt(max(0.0, np.vdot(a, a).real - abs(overlap) ** 2)))
    return leak, float(np.linalg.norm(A[:, 0] - t))


def claim_holds(cert: dict, margin: float = 1e-9):
    """True / False: the criterion of the claim holds / is violated; None: too close to call."""
    claim = cert["claim"]
    atol = int(claim["atol"][0]) / int(claim["atol"][1])
    if claim["type"] == "equivalence":
        values = [equivalence_distance(cert)]
    else:
        values = list(state_distances(cert))
    if any(v is None for v in values):
        return None
    worst = max(values)
    if abs(worst - atol) < margin:
        return None
    return worst <= atol
