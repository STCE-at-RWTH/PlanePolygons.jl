module PlanePolygons
using StaticArrays
using LinearAlgebra

export Basis, change_basis, change_of_basis_matrix
export Line, Point, Vec
export are_points_collinear,
    are_points_collinear_between,
    direction_of,
    is_in_neighborhood,
    is_other_point_on_line,
    left_normal,
    line_intersect,
    lines_coincident,
    lines_parallel,
    orthogonal_projection,
    point_in_left_half_plane,
    point_in_right_half_plane,
    point_on,
    right_normal,
    vector_projection,
    vectors_parallel

export ClockwiseOrientedPolygon, SizedClockwiseOrientedPolygon
export ClosedPolygon, MClosedPolygon, SClosedPolygon
export are_polygons_intersecting,
    cut_poly_with_line,
    edge_directions,
    edge_ends,
    edge_lines,
    edge_starts,
    edge_tangents,
    inward_edge_normals,
    num_vertices,
    outward_edge_normals,
    point_inside,
    poly_area,
    poly_intersection,
    poly_line_intersections,
    polygons_equal

const _HOW_CLOSE_IS_TOO_CLOSE = 1.0e-12

include("dtypes.jl")
include("bases.jl")
include("interface.jl")

end
