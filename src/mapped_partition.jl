"""
    MappedPartition

A coarse partition derived from a fine one and a group map. Each record is assigned
with the fine partition first, and its fine group is then sent to a coarse group. A
record the fine partition drops is dropped here too. Built by `mapped_partition`.

`compute_matrix` on a `MappedPartition` built from `f` gives the same matrix as
`compute_matrix` on `f.domain` followed by `coarsen` along `f`, when the population is
the participant mass (`population=nothing`). The two routes assign every record the
same way by construction.

# Fields
- `base`: the fine partition the records are assigned with; never a `MappedPartition`
- `layout`: the partition whose groups the result has; never a `MappedPartition`
- `index`: the group of `layout` that each group of `base` is sent to
- `labels`: the group labels, by default those of `layout`

`MappedPartition(map::PartitionMap, labels)` builds one from a partition map, and
checks that neither end is a `MappedPartition`, that `map` sends every fine group to a
coarse group, and that there is one label per coarse group. The map is stored as a
vector rather than as the `PartitionMap`, whose `FinFunction` field has an abstract type:
a coarsened matrix stores its partition, and Enzyme cannot differentiate through a
returned value holding a field of abstract type. `partition_map(p)` rebuilds it.

Two `MappedPartition`s are `==` when their fine partitions assign records the same way
(`same_assignment`, which compares columns too), their maps send the fine groups to the
same coarse groups, their coarse partitions have the same groups, and their labels
agree. This compares how the partitions were built: two built differently can compare
`!=` even if they assign every record alike. A `MappedPartition` is never `==` to an
ordinary partition, even when they assign every record of a particular survey alike;
`agrees_on` checks that.
"""
struct MappedPartition{D,B<:AbstractPartition,L<:AbstractPartition{D}} <: AbstractPartition{D}
    base::B
    layout::L
    index::Vector{Int}
    labels::Vector{String}

    function MappedPartition(map::PartitionMap, labels::AbstractVector{<:AbstractString})
        base, layout = map.domain, map.codomain
        base isa MappedPartition && throw(ArgumentError(
            "the fine partition of a MappedPartition must not itself be a MappedPartition"))
        layout isa MappedPartition && throw(ArgumentError(
            "the coarse partition of a MappedPartition must not itself be a MappedPartition"))
        assignments = _assignments(map)
        length(assignments) == n_groups(base) || throw(ArgumentError(
            "map length $(length(assignments)) ≠ fine groups $(n_groups(base))"))
        all(a -> 1 <= a <= n_groups(layout), assignments) || throw(ArgumentError(
            "all map values must be in 1:$(n_groups(layout))"))
        length(labels) == n_groups(layout) || throw(ArgumentError(
            "length(labels) $(length(labels)) ≠ coarse groups $(n_groups(layout))"))
        new{dimension(layout),typeof(base),typeof(layout)}(
            base, layout, assignments, collect(String, labels))
    end
end

# The fine partition records are assigned with, and the group map, as a vector.
_base(p::MappedPartition) = p.base
_base_assignments(p::MappedPartition) = p.index

_layout(p::AbstractPartition) = p
_layout(p::MappedPartition) = p.layout

"""
    partition_map(p::MappedPartition) -> PartitionMap

The map `p` was built from, from its fine partition to its coarse one.
"""
partition_map(p::MappedPartition) = PartitionMap(p.base, p.layout, p.index)

"""
    mapped_partition(f::PartitionMap; labels=group_labels(f.codomain))

The coarse partition derived from `f`: each record is assigned with `f.domain` and
its group is then sent along `f`. The result has the groups of `f.codomain`, and its
labels unless `labels` is given.

If `f.domain` is itself a `MappedPartition`, the result is built from that
partition's own fine partition and the composite group map, so building in two steps
gives a partition `==` to building in one.

A matrix built at the result is not at `f.codomain`'s partition. To coarsen a matrix
built at `f.domain` onto the result, use `mapped_partition_map(f)`.

The labels describe the coarse groups only as far as `f` does. An interval map whose
coarse partition starts above the fine one sends the lowest fine groups into the first
coarse group, so with `PartitionMap(AgePartition([0, 5, 18]), AgePartition([5, 18]))`
the group labelled `[5,18)` also holds ages 0 to 4. Pass `labels` to relabel.

# Example
```julia
fine = CategoricalPartition(:eth, ["a", "b", "c"])
coarse = CategoricalPartition(:eth, ["ab", "c"])
f = PartitionMap(fine, coarse, Dict("a" => "ab", "b" => "ab", "c" => "c"))
merged = mapped_partition(f)    # assigns the raw values "a" and "b" to group "ab"
```
"""
function mapped_partition(f::PartitionMap;
                          labels::AbstractVector{<:AbstractString}=group_labels(f.codomain))
    layout = _layout(f.codomain)
    d = f.domain
    if d isa MappedPartition
        step = PartitionMap(_layout(d), layout, _assignments(f))
        return MappedPartition(step ∘ partition_map(d), labels)
    end
    MappedPartition(PartitionMap(d, layout, _assignments(f)), labels)
end

"""
    mapped_partition(p::MappedPartition, g::PartitionMap; labels=group_labels(g.codomain))

Send the groups of `p` further along `g`. The domain of `g` must be `p` itself or have
the same groups as `p`'s coarse partition. The result is built from `p`'s fine
partition and the composite group map.
"""
function mapped_partition(p::MappedPartition, g::PartitionMap;
                          labels::AbstractVector{<:AbstractString}=group_labels(g.codomain))
    gd = g.domain
    ok = gd isa MappedPartition ? same_partition(gd, p) : same_partition(gd, _layout(p))
    ok || throw(ArgumentError(
        "the domain of g must be the mapped partition or have the same groups as its coarse partition"))
    step = PartitionMap(_layout(p), _layout(g.codomain), _assignments(g))
    MappedPartition(step ∘ partition_map(p), labels)
end

"""
    mapped_partition_map(f::PartitionMap; labels=group_labels(f.codomain))

The map `f`, aimed at `mapped_partition(f; labels)` instead of `f.codomain`. Coarsening a
matrix built at `f.domain` along it gives a matrix at the same partition as one built
directly at `mapped_partition(f)`, so the two can be compared and combined with `⊕`.

# Example
```julia
h = mapped_partition_map(f)
coarsen(compute_matrix(survey, f.domain), h)    # at partition h.codomain
compute_matrix(survey, h.codomain)              # same partition, same matrix
```
"""
mapped_partition_map(f::PartitionMap;
                     labels::AbstractVector{<:AbstractString}=group_labels(f.codomain)) =
    PartitionMap(f.domain, mapped_partition(f; labels), _assignments(f))

function assign_participant_group(p::MappedPartition, row)
    grp = assign_participant_group(_base(p), row)
    grp === nothing ? nothing : _base_assignments(p)[grp]
end

function assign_contact_group(p::MappedPartition, row)
    grp = assign_contact_group(_base(p), row)
    grp === nothing ? nothing : _base_assignments(p)[grp]
end

same_partition(a::MappedPartition, b::MappedPartition) =
    same_assignment(_base(a), _base(b)) && _base_assignments(a) == _base_assignments(b) &&
    same_partition(_layout(a), _layout(b)) && a.labels == b.labels

same_assignment(a::MappedPartition, b::MappedPartition) = same_partition(a, b)

_assignment_key(p::MappedPartition) =
    (:mapped, _assignment_key(_base(p)), _base_assignments(p), _partition_key(_layout(p)),
     p.labels)
_partition_key(p::MappedPartition) = _assignment_key(p)

# ---------------------------------------------------------------------------
# Checking a coarse partition against a survey
# ---------------------------------------------------------------------------

# The first record of `survey` whose group under `f.codomain` is not its group under
# `f.domain` sent along `f`, or `nothing` if every record agrees. Every participant and
# every contact is assigned under both partitions first, as `compute_matrix` assigns
# every record before dropping any, so a record either build would reject throws here
# too. Participants are then compared, then contacts. A contact is compared only if its
# participant exists and has a group: `compute_matrix` drops every other contact on both
# routes, whatever its own group.
function _first_assignment_mismatch(survey::ContactSurvey, f::PartitionMap)
    fmap = _assignments(f)
    push(grp) = grp === nothing ? nothing : fmap[grp]

    fine_part = [assign_participant_group(f.domain, row) for row in eachrow(survey.participants)]
    coarse_part = [assign_participant_group(f.codomain, row) for row in eachrow(survey.participants)]
    fine_cnt = [assign_contact_group(f.domain, row) for row in eachrow(survey.contacts)]
    coarse_cnt = [assign_contact_group(f.codomain, row) for row in eachrow(survey.contacts)]

    for k in eachindex(fine_part)
        expected = push(fine_part[k])
        expected == coarse_part[k] || return (kind=:participant, row=k, fine=fine_part[k],
                                              expected=expected, actual=coarse_part[k])
    end

    part_index = _participant_index(survey)
    for k in eachindex(fine_cnt)
        i = get(part_index, survey.contacts.part_id[k], nothing)
        (i === nothing || fine_part[i] === nothing) && continue
        expected = push(fine_cnt[k])
        expected == coarse_cnt[k] || return (kind=:contact, row=k, fine=fine_cnt[k],
                                             expected=expected, actual=coarse_cnt[k])
    end
    return nothing
end

_describe_group(p::AbstractPartition, grp) =
    grp === nothing ? "no group" : "group $grp ($(group_labels(p)[grp]))"

"""
    agrees_on(survey, f::PartitionMap) -> Bool

Whether `f.codomain` assigns every record of `survey` the group that `f.domain`
assigns it, sent along `f`, with the same records dropped. When it holds,
`compute_matrix(survey, f.codomain)` gives the same matrix as
`compute_matrix(survey, f.domain)` followed by `coarsen` along `f`, with
`population=nothing`, or with an external population calibrated within each coarse
participant group (see `compute_matrix`).

Every participant is compared. A contact is compared only if its participant exists
and has a group, since `compute_matrix` drops every other contact on both routes, so
its group cannot change either matrix. Every record is still assigned under both
partitions, so, like `compute_matrix`, this throws on a record either partition cannot
assign (a missing column, or a value of the wrong type) instead of returning `false`.
The assignments are recomputed on every call, so the answer is about the survey as it
is now. See `validate_assignment` for a version that reports the first mismatch.
"""
agrees_on(survey::ContactSurvey, f::PartitionMap) =
    _first_assignment_mismatch(survey, f) === nothing

"""
    validate_assignment(survey, f::PartitionMap) -> true

Return `true` if `agrees_on(survey, f)`. Otherwise throw an `ArgumentError` naming the
first record that disagrees: whether it is a participant or contact row, its row
number, the group it gets from `f.domain` sent along `f`, and the group it gets from
`f.codomain`.
"""
function validate_assignment(survey::ContactSurvey, f::PartitionMap)
    m = _first_assignment_mismatch(survey, f)
    m === nothing && return true
    throw(ArgumentError(
        "$(m.kind) row $(m.row): expected $(_describe_group(f.codomain, m.expected)) " *
        "from fine $(_describe_group(f.domain, m.fine)), " *
        "but the coarse partition assigns $(_describe_group(f.codomain, m.actual))"))
end
