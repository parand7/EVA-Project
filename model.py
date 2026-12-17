# -*- coding: utf-8 -*-
"""
Thermal circuit of a two-zone building (EVA project).

Plan (view from above, north up):

        N
   +------------+---------+
   |            |         |
 W |   zone 1   D  zone 2 | E
   |  5.00 m    |  3.50 m |   depth 4.50 m, height 3 m
   +----[ W1 ]--+--[W2]---+
        S

- Zone 1 (west): outer walls N + W + S, window W1 in the south wall.
- Zone 2 (east): outer walls N + E + S, window W2 in the south wall.
- Partition wall (concrete) between the zones with a closed wooden door D.
- Floor and ceiling are adiabatic (heated floors above and below).

Thermal circuit: 15 temperature nodes, 23 flow branches (numbered from 0).
Nodes and branches are numbered along the path outdoors -> zone 1 -> partition wall
-> zone 2 -> outdoors.

Outer wall and air of zone 1
 θ0   outdoor surface of the outer wall
 θ1   concrete (middle)
 θ2   concrete / insulation interface
 θ3   insulation (middle)
 θ4   indoor surface of the outer wall
 θ5   indoor air of zone 1
Partition wall
 θ6   surface in zone 1
 θ7   concrete (middle)
 θ8   surface in zone 2
Air and outer wall of zone 2
 θ9   indoor air of zone 2
 θ10  indoor surface of the outer wall
 θ11  insulation (middle)
 θ12  concrete / insulation interface
 θ13  concrete (middle)
 θ14  outdoor surface of the outer wall

Branches: main path through the walls q0-q15, direct branches q16-q22
 q0   To -> θ0     outdoor convection
 q1   θ0 -> θ1     conduction, half concrete
 q2   θ1 -> θ2     conduction, half concrete
 q3   θ2 -> θ3     conduction, half insulation
 q4   θ3 -> θ4     conduction, half insulation
 q5   θ4 -> θ5     indoor convection + radiation
 q6   θ5 -> θ6     indoor convection + radiation, partition (zone 1)
 q7   θ6 -> θ7     conduction, half partition
 q8   θ7 -> θ8     conduction, half partition
 q9   θ8 -> θ9     indoor convection + radiation, partition (zone 2)
 q10  θ10 -> θ9    indoor convection + radiation
 q11  θ11 -> θ10   conduction, half insulation
 q12  θ12 -> θ11   conduction, half insulation
 q13  θ13 -> θ12   conduction, half concrete
 q14  θ14 -> θ13   conduction, half concrete
 q15  To -> θ14    outdoor convection
 q16  To -> θ5     window (glazing)
 q17  To -> θ5     ventilation (advection)
 q18  T_sp -> θ5   P-controller (HVAC)
 q19  θ5 -> θ9     closed door
 q20  To -> θ9     window (glazing)
 q21  To -> θ9     ventilation (advection)
 q22  T_sp -> θ9   P-controller (HVAC)
In both zones the flows are positive from outdoors to the indoor air.
"""
import numpy as np
import pandas as pd

# ---------------------------------------------------------------- geometry
H = 3.0            # m, room height
D = 4.50           # m, depth of both zones (= length of partition wall)
L1 = 5.00          # m, width of zone 1 (outer walls: L1 + D + L1 = 14.5 m)
L2 = 3.50          # m, width of zone 2 (outer walls: L2 + D + L2 = 11.5 m)

S_w1 = 1.5 * 1.2   # m², window of zone 1 (south)
S_w2 = 1.2 * 1.2   # m², window of zone 2 (south)
S_door = 0.9 * 2.1  # m², door in the partition wall

# opaque outer-wall areas per orientation (m²)
walls = {
    "zone 1": {"N": L1 * H, "W": D * H, "S": L1 * H - S_w1},
    "zone 2": {"N": L2 * H, "E": D * H, "S": L2 * H - S_w2},
}
S_o1 = sum(walls["zone 1"].values())    # outer wall, zone 1
S_o2 = sum(walls["zone 2"].values())    # outer wall, zone 2
S_p = D * H - S_door                    # partition wall without door
V1 = L1 * D * H                         # m³, air volume zone 1
V2 = L2 * D * H                         # m³, air volume zone 2

# --------------------------------------------------------------- materials
air = {"ρ": 1.2, "c": 1050}             # kg/m³, J/(kg·K)
concrete = {"λ": 0.55, "ρ": 2300, "c": 880}
insulation = {"λ": 0.05, "ρ": 55, "c": 1210}
w_c = 0.15         # m, concrete layer of the outer wall
w_i = 0.07         # m, insulation layer of the outer wall
w_p = 0.10         # m, concrete partition wall

h_out = 25.0       # W/(m²·K), outdoor convection
h_in = 8.0         # W/(m²·K), indoor convection + long-wave radiation
U_win = 1.1        # W/(m²·K), double glazing (incl. surface coefficients)
λ_door, w_door = 0.15, 0.04             # wooden door
U_door = 1 / (1 / h_in + w_door / λ_door + 1 / h_in)

α_wall = 0.25      # short-wave absorptance of the outer wall surface
τ_win = 0.60       # short-wave transmittance of the window
ACH = 0.5          # 1/h, air changes per hour (ventilation + infiltration)

# ------------------------------------------------------------------- nodes
# node numbers of each zone, from the outdoor surface to the indoor air:
# outdoor surface, concrete, interface, insulation, indoor surface, air
NODES = [[0, 1, 2, 3, 4, 5],            # zone 1
         [14, 13, 12, 11, 10, 9]]       # zone 2

# branch numbers of each zone, from outdoors to the indoor air: outdoor
# convection, 2 x concrete, 2 x insulation, indoor convection; then window,
# ventilation, controller
BRANCHES = [[0, 1, 2, 3, 4, 5, 16, 17, 18],          # zone 1
            [15, 14, 13, 12, 11, 10, 20, 21, 22]]    # zone 2


def conductances(Kp1=1e3, Kp2=1e3, ach=ACH):
    """Conductances of the 23 branches, W/K."""
    G = np.zeros(23)
    for z, (S, Sw, V, Kp) in enumerate([(S_o1, S_w1, V1, Kp1),
                                         (S_o2, S_w2, V2, Kp2)]):
        q = BRANCHES[z]
        G[q[0]] = h_out * S
        G[q[1]] = G[q[2]] = concrete["λ"] / (w_c / 2) * S
        G[q[3]] = G[q[4]] = insulation["λ"] / (w_i / 2) * S
        G[q[5]] = h_in * S
        G[q[6]] = U_win * Sw
        G[q[7]] = air["ρ"] * air["c"] * ach / 3600 * V
        G[q[8]] = Kp
    G[6] = h_in * S_p
    G[7] = G[8] = concrete["λ"] / (w_p / 2) * S_p
    G[9] = h_in * S_p
    G[19] = U_door * S_door
    return G


def capacities():
    """Capacities of the 15 nodes, J/K (0 = node without capacity)."""
    C = np.zeros(15)
    for z, (S, V) in enumerate([(S_o1, V1), (S_o2, V2)]):
        n = NODES[z]
        C[n[1]] = concrete["ρ"] * concrete["c"] * w_c * S
        C[n[3]] = insulation["ρ"] * insulation["c"] * w_i * S
        C[n[5]] = air["ρ"] * air["c"] * V
    C[7] = concrete["ρ"] * concrete["c"] * w_p * S_p
    return C


def incidence():
    """Incidence matrix A (23 branches x 15 nodes)."""
    A = np.zeros([23, 15])
    for z in range(2):
        q, n = BRANCHES[z], NODES[z]
        A[q[0], n[0]] = 1                       # To -> outdoor surface
        for i in range(1, 6):                     # chain through the wall
            A[q[i], n[i - 1]], A[q[i], n[i]] = -1, 1
        A[q[6], n[5]] = 1                       # window: To -> air
        A[q[7], n[5]] = 1                       # ventilation: To -> air
        A[q[8], n[5]] = 1                       # controller: T_sp -> air
    A[6, 5], A[6, 6] = -1, 1
    A[7, 6], A[7, 7] = -1, 1
    A[8, 7], A[8, 8] = -1, 1
    A[9, 8], A[9, 9] = -1, 1
    A[19, 5], A[19, 9] = -1, 1                   # door: zone 1 -> zone 2
    return A


def build_TC(Kp1=1e3, Kp2=1e3, ach=ACH):
    """Thermal circuit as the dict used by dm4bem.tc2ss."""
    θ = [f"θ{i}" for i in range(15)]
    q = [f"q{i}" for i in range(23)]

    b = pd.Series(0, index=q, dtype=object)
    b[["q0", "q15", "q16", "q17", "q20", "q21"]] = "To"
    b["q18"], b["q22"] = "Ti_sp1", "Ti_sp2"

    f = pd.Series(0, index=θ, dtype=object)
    f["θ0"], f["θ4"], f["θ5"] = "Φo1", "Φi1", "Qa1"
    f["θ14"], f["θ10"], f["θ9"] = "Φo2", "Φi2", "Qa2"

    y = pd.Series(0.0, index=θ)
    y[["θ5", "θ9"]] = 1

    return {"A": pd.DataFrame(incidence(), index=q, columns=θ),
            "G": pd.Series(conductances(Kp1, Kp2, ach), index=q),
            "C": pd.Series(capacities(), index=θ),
            "b": b, "f": f, "y": y}


def UA(ach=ACH):
    """Overall heat-loss coefficients (W/K) of each zone to outdoors."""
    out = {}
    for name, S, Sw, V in [("zone 1", S_o1, S_w1, V1),
                           ("zone 2", S_o2, S_w2, V2)]:
        R_wall = (1 / h_out + w_c / concrete["λ"]
                  + w_i / insulation["λ"] + 1 / h_in)
        out[name] = (S / R_wall + U_win * Sw
                     + air["ρ"] * air["c"] * ach / 3600 * V)
    R_p = 2 / h_in + w_p / concrete["λ"]
    out["between zones"] = S_p / R_p + U_door * S_door
    return out
