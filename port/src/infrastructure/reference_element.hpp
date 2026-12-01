// Port of the reference cube from LFRic's reference_element_mod.
// Entity indices are zero-based here; the ordering is LFRic's.
#pragma once

#include <array>

#include "infrastructure/constants.hpp"

namespace lfric::ref {

// Faces
inline constexpr int W = 0, S = 1, E = 2, N = 3, B = 4, T = 5;
// Vertices
inline constexpr int SWB = 0, SEB = 1, NEB = 2, NWB = 3, SWT = 4, SET = 5, NET = 6, NWT = 7;
// Edges
inline constexpr int WB = 0, SB = 1, EB = 2, NB = 3, SW = 4, SE = 5, NE = 6, NW = 7,
                     WT = 8, ST = 9, ET = 10, NT = 11;

inline constexpr int n_faces = 6;
inline constexpr int n_faces_h = 4;  // "horizontal" faces: those crossed moving horizontally
inline constexpr int n_edges = 12;
inline constexpr int n_edges_2d = 4;
inline constexpr int n_verts = 8;
inline constexpr int n_verts_2d = 4;

// vertex_coords[vertex][axis]
inline constexpr std::array<std::array<r_def, 3>, 8> vertex_coords = {{
    {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 1.0, 0.0},
    {0.0, 0.0, 1.0}, {1.0, 0.0, 1.0}, {1.0, 1.0, 1.0}, {0.0, 1.0, 1.0}}};

// normal_to_face[face][axis]
inline constexpr std::array<std::array<r_def, 3>, 6> normal_to_face = {{
    {1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, -1.0, 0.0},
    {0.0, 0.0, 1.0}, {0.0, 0.0, 1.0}}};

// tangent_to_edge[edge][axis]: x for the south and north edges, y for the
// west and east ones, z for the vertical ones.
inline constexpr std::array<std::array<r_def, 3>, 12> tangent_to_edge = {{
    {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0},
    {0.0, 0.0, 1.0}, {0.0, 0.0, 1.0}, {0.0, 0.0, 1.0}, {0.0, 0.0, 1.0},
    {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}}};

// edge_on_face[face][i]
inline constexpr int edge_on_face[6][4] = {{WB, SW, WT, NW}, {SB, SE, ST, SW}, {EB, NE, ET, SE},
                                           {NB, NE, NT, NW}, {WB, SB, EB, NB}, {WT, ST, ET, NT}};

}  // namespace lfric::ref
