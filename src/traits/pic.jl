Base.@kwdef struct PICResult
    contrasts::Vector{Float64} = Float64[]
    nodes::Vector{Int32} = Int32[]
    distances::Vector{Float64} = Float64[]
    ancestral_values::Vector{Float64} = Float64[]
    tip_labels::Vector{String} = String[]
    scaled::Bool = true
    weighted::Bool = true
end

function _validate_pic_tree(tree::CompactTree)
    tree.ntips >= 2 || throw(ArgumentError("PIC requires at least two tips"))
    all(isfinite, tree.edge_length) && all(>(0), tree.edge_length) ||
        throw(ArgumentError("PIC requires finite, strictly positive branch lengths"))
    for node in tree.postorder_internal
        length(tree.children[Int(node)]) == 2 || throw(ArgumentError("PIC currently requires a strictly bifurcating tree"))
    end
end

struct _PICWorkspace
    state::Vector{Float64}
    variance::Vector{Float64}
    distances::Vector{Float64}
    weights::Vector{NTuple{2,Float64}}
    contrasts::Vector{Float64}
end

function _PICWorkspace(tree::CompactTree)
    n = length(tree.postorder_internal)
    return _PICWorkspace(zeros(tree.nnodes), zeros(tree.nnodes), zeros(n),
        Vector{NTuple{2,Float64}}(undef, n), zeros(n))
end

function _pic_geometry!(work::_PICWorkspace, tree::CompactTree, lengths)
    @inbounds for (i, node) in enumerate(tree.postorder_internal)
        edge1, edge2 = tree.first_child_edge[node], tree.last_child_edge[node]
        child1, child2 = tree.child_of_edge[edge1], tree.child_of_edge[edge2]
        v1 = work.variance[child1] + lengths[edge1]
        v2 = work.variance[child2] + lengths[edge2]
        total = v1 + v2
        0.0 < total < Inf || return false
        work.distances[i] = total
        work.weights[i] = (v2 / total, v1 / total)
        work.variance[node] = min(v1, v2) * (max(v1, v2) / total)
    end
    return true
end

function _pic_values!(work::_PICWorkspace, tree::CompactTree, values; scaled::Bool = true)
    @inbounds for (i, tip) in enumerate(tree.tip_ids)
        work.state[tip] = values[i]
    end
    @inbounds for (i, node) in enumerate(tree.postorder_internal)
        child1, child2 = tree.children[node]
        x1, x2 = work.state[child1], work.state[child2]
        w1, w2 = work.weights[i]
        raw = x1 - x2
        work.contrasts[i] = scaled ? raw / sqrt(work.distances[i]) : raw
        work.state[node] = w1 * x1 + w2 * x2
    end
    return work.contrasts
end

function phylogenetic_contrasts(tree::CompactTree, trait::AbstractVector{<:Real};
    scaled::Bool = true,
    weighted::Bool = true,
    tip_labels::Union{Nothing, AbstractVector{<:AbstractString}} = nothing,
)
    values = _trait_in_tree_order(tree, trait, tip_labels)
    _validate_pic_tree(tree)
    work = _PICWorkspace(tree)
    lengths = weighted ? tree.edge_length : ones(tree.nedges)
    _pic_geometry!(work, tree, lengths) || throw(ArgumentError("PIC requires finite positive contrast variances"))
    _pic_values!(work, tree, values; scaled = scaled)
    return PICResult(
        contrasts = work.contrasts,
        nodes = copy(tree.postorder_internal),
        distances = work.distances,
        ancestral_values = work.state[tree.postorder_internal],
        tip_labels = copy(tree.tip_labels),
        scaled = scaled,
        weighted = weighted,
    )
end
