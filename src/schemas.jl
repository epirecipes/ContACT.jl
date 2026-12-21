"""
ACSet schemas for contact surveys and matrices.

This module leverages Catlab's ACSet machinery to provide:

1. **Schema-enforced survey structure**: Type-safe joins between participants
   and contacts, preventing structural errors at construction time.

2. **Functorial data migration (Σ, Δ, Π)**: The intended data-migration framework
   comprises covariant migration by left Kan extension (Σ), restriction by
   precomposition/pullback (Δ), and right Kan extension (Π). ContACT currently
   implements `migrate_coarsen`, which is the Σ migration for each group-labelled
   family `X → G`; no universal property has been established for the migration of
   the complete `ContactSurveyACSet`.

3. **Structured cospans for open contact matrices**: Composable interfaces
   where shared age groups form the boundary.

4. **Undirected wiring diagrams**: Declarative specification of how
   setting-specific matrices compose.

These provide functionality beyond what plain structs offer:
- Schema validation at construction
- Automatic bookkeeping during composition
- Formal category-theoretic operations (pushouts, pullbacks)
- Diagrammatic reasoning via wiring diagrams
"""

using Catlab
using Catlab.CategoricalAlgebra
using Catlab.WiringDiagrams
using Catlab.WiringDiagrams.UndirectedWiringDiagrams: AbstractUWD
using Catlab.Programs: @relation

# ---------------------------------------------------------------------------
# Schema: ContactSurveySchema
# ---------------------------------------------------------------------------

"""
ACSet schema for a contact survey.

Objects:
- P (Participants)
- C (Contacts)
- G (Age Groups)

Morphisms:
- part_group: P → G (participant's age group)
- cnt_group: C → G (contact's age group)
- reporter: C → P (which participant reported this contact)

This schema makes the foreign-key relationships between participants,
contacts, and age groups explicit and type-checked.
"""
@present SchContactSurvey(FreeSchema) begin
    P::Ob    # Participants
    C::Ob    # Contacts
    G::Ob    # Age groups
    reporter::Hom(C, P)      # contact → participant who reported it
    part_group::Hom(P, G)    # participant → their age group
    cnt_group::Hom(C, G)     # contact → their age group
end

@abstract_acset_type AbstractContactSurveyACSet

@acset_type ContactSurveyACSet(SchContactSurvey,
    index=[:reporter, :part_group, :cnt_group]) <: AbstractContactSurveyACSet

# ---------------------------------------------------------------------------
# Schema: ContactMatrixSchema (labelled)
# ---------------------------------------------------------------------------

"""
ACSet schema for a contact matrix with labels.

Objects:
- G (Age Groups — shared with survey schema)
- E (Entries — matrix cells)

Morphisms:
- row_group: E → G (row age group = "contacted")
- col_group: E → G (column age group = "contactor")

Attributes:
- value: E → ℝ (matrix entry value)
- gname: G → Name (group label)
- pop: G → ℝ (population)
"""
@present SchContactMatrix(FreeSchema) begin
    G::Ob
    E::Ob
    row_group::Hom(E, G)
    col_group::Hom(E, G)
    Value::AttrType
    Name::AttrType
    Pop::AttrType
    value::Attr(E, Value)
    gname::Attr(G, Name)
    pop::Attr(G, Pop)
end

@acset_type ContactMatrixACSet(SchContactMatrix,
    index=[:row_group, :col_group])

# ---------------------------------------------------------------------------
# Open contact matrices (structured cospans for composition)
# ---------------------------------------------------------------------------

const OpenContactMatrixOb, OpenContactMatrix =
    OpenACSetTypes(ContactMatrixACSet, :G)

"""
    OpenContactMatrixOb

Interface object type for open contact matrices. Age groups are exposed as
composition boundaries.
"""
OpenContactMatrixOb

"""
    OpenContactMatrix

Structured cospan type for open contact matrices, composable along the groups
they share at a boundary.

Composition is the ACSet pushout, performed by Catlab's `oapply` over an
undirected wiring diagram. Only `G` is exposed, so entries are never identified:
the composite's entry set is the disjoint union of the parts', and a glued group
carries one entry from each part. The contributions are added when a matrix is
read back out with [`ContactMatrix`](@ref), not by the pushout itself.

Build one with the `OpenContactMatrix(cm, legs...)` constructor documented below.
"""
OpenContactMatrix

const LabelledContactMatrix = ContactMatrixACSet{Float64, String, Float64}

# ---------------------------------------------------------------------------
# Building open contact matrices
# ---------------------------------------------------------------------------

"""
    OpenContactMatrix(cm::ContactMatrix, legs...)

Present `cm` as an open contact matrix — a structured cospan whose apex is the
matrix and whose feet are the groups exposed for composition. Mirrors
AlgebraicPetri's `Open(::AbstractPetriNet, legs...)`.

Each argument is one leg (one interface), naming its groups by index, by label,
or by Boolean mask, as elsewhere in the package; a bare index or label is taken
as a singleton leg. With no legs, every group is exposed as its own leg, as in
AlgebraicPetri.

Composition glues along the legs and is additive on entries, so it is the
partial-overlap generalisation of [`compose_matrices`](@ref) (`⊕`): when both
matrices expose all of their groups against a common boundary, the composite
*is* `a ⊕ b`. Populations and labels of glued groups must agree — Catlab rejects
the composite otherwise, since the feet would not be equal.

!!! warning "Additive semantics"
    Summing at a shared group is right for matrices measuring *disjoint contact
    channels* (settings, layers) over overlapping group sets. It double-counts if
    the parts measure the *same* channel over overlapping group ranges — two
    surveys covering adjacent age ranges are not composed by gluing them.
    Group pairs that appear in no single part are zero in the composite: the
    parts interact only through the shared boundary.

The unit semantics tag does not survive the trip — the ACSet schema has no slot
for it — so [`ContactMatrix`](@ref) requires it back on the way out. Since the
conversions are linear and diagonal, additive composition is natural with
respect to them: composing then reinterpreting equals reinterpreting then
composing. Do not mix representations across the boxes of one diagram.

Entries and populations keep their number types, so `Rational` input stays exact
and ForwardDiff and ReverseDiff can differentiate through composition. Every open
matrix stores them as `Real`, so boxes of different number types, such as a
differentiated one and a constant one, can be glued; [`ContactMatrix`](@ref) reads
the composite back with the promoted type of the numbers it holds.

# Example
```julia
using Catlab: oapply, @relation   # `using Catlab` would also bring in Catlab's own `⊕`

diagram = @relation (child, adult, elder) begin
    home(child, adult)
    work(adult, elder)
end
composite = oapply(diagram, [OpenContactMatrix(cm_home, "[0,18)", "[18,65)"),
                             OpenContactMatrix(cm_work, "[18,65)", "65+")])
total = ContactMatrix(composite, MeanContacts())
```
"""
function OpenContactMatrix(cm::ContactMatrix, legs...)
    n = n_groups(cm)
    specs = isempty(legs) ? ntuple(identity, n) : legs
    feet = map(spec -> FinFunction(_group_indices(cm, spec), n), specs)
    # `oapply` needs every box to have the same type, whatever numbers each one holds.
    acs = _fill_contact_acset!(ContactMatrixACSet{Real,String,Real}(), cm)
    OpenContactMatrix{Real,String,Real}(acs, feet...)
end

"""
    ContACT.Open(cm::ContactMatrix, legs...)

Alias for [`OpenContactMatrix`](@ref), spelled as in AlgebraicPetri.

Deliberately **not exported**: AlgebraicPetri exports `Open`, and ContACT is
meant to sit alongside it in one pipeline, where two exported `Open`s would make
the bare name ambiguous at every use site. Call it as `ContACT.Open`, or use
`OpenContactMatrix`.
"""
const Open = OpenContactMatrix

# ---------------------------------------------------------------------------
# Constructors
# ---------------------------------------------------------------------------

"""
    ContactSurveyACSet(survey::ContactSurvey, partition::AbstractPartition; skip_invalid=false)

Convert a plain `ContactSurvey` into an ACSet representation with
age groups assigned according to `partition`.

By default, rows whose reporter or age cannot be assigned are rejected. Pass
`skip_invalid=true` to keep the part but leave the invalid relationship unset.
"""
function ContactSurveyACSet(survey::ContactSurvey, partition::AbstractPartition; skip_invalid::Bool=false)
    acs = ContactSurveyACSet()
    n = n_groups(partition)

    # Add age groups
    add_parts!(acs, :G, n)

    # Add participants with group assignments
    n_parts = nrow(survey.participants)
    add_parts!(acs, :P, n_parts)
    for (i, row) in enumerate(eachrow(survey.participants))
        grp = assign_participant_group(partition, row)
        if grp === nothing
            skip_invalid && continue
            throw(ArgumentError("participant row $i cannot be assigned to partition $(dimension(partition))"))
        end
        set_subpart!(acs, i, :part_group, grp)
    end

    # Add contacts with group assignments and reporter links
    part_id_to_idx = _participant_index(survey)
    n_contacts = nrow(survey.contacts)
    add_parts!(acs, :C, n_contacts)
    for k in 1:n_contacts
        pid = survey.contacts.part_id[k]
        idx = get(part_id_to_idx, pid, nothing)
        if idx === nothing
            skip_invalid && continue
            throw(ArgumentError("contact row $k references unknown participant id $pid"))
        end
        set_subpart!(acs, k, :reporter, idx)

        grp = assign_contact_group(partition, survey.contacts[k, :])
        if grp === nothing
            skip_invalid && continue
            throw(ArgumentError("contact row $k cannot be assigned to partition $(dimension(partition))"))
        end
        set_subpart!(acs, k, :cnt_group, grp)
    end

    return acs
end

"""
    LabelledContactMatrix(cm::ContactMatrix)

Convert a `ContactMatrix` to an ACSet representation.
"""
LabelledContactMatrix(cm::ContactMatrix) = _fill_contact_acset!(LabelledContactMatrix(), cm)

# Adds cm's groups, with their labels and populations, and its entries to an empty
# contact-matrix ACSet, converting to the ACSet's attribute types.
function _fill_contact_acset!(acs::ContactMatrixACSet, cm::ContactMatrix)
    n = n_groups(cm)
    M = matrix(cm)
    pop = population(cm)
    labels = group_labels(cm)

    # Add groups with labels and population
    add_parts!(acs, :G, n)
    for i in 1:n
        set_subpart!(acs, i, :gname, labels[i])
        set_subpart!(acs, i, :pop, pop[i])
    end

    # Add matrix entries
    for j in 1:n, i in 1:n
        eid = add_part!(acs, :E)
        set_subpart!(acs, eid, :row_group, i)
        set_subpart!(acs, eid, :col_group, j)
        set_subpart!(acs, eid, :value, M[i, j])
    end

    return acs
end

"""
    ContactMatrix(acs::ContactMatrixACSet, semantics::UnitSemantics; dimension=:group)
    ContactMatrix(sc::OpenContactMatrix, semantics::UnitSemantics; dimension=:group)

Read a `ContactMatrix` back out of an ACSet, such as a composite of open
matrices. On a matrix converted with [`LabelledContactMatrix`](@ref) it recovers
the entries, populations and labels, but not the partition type (see below).

Entries sharing a `(row, column)` group pair are **summed**, which is what makes
this the reduction of a pushout: composition unions the entry sets rather than
adding numbers, and the addition happens here. Pairs with no entry are zero.

`semantics` is required, not defaulted: the schema carries no unit tag, so it
cannot be recovered and guessing it would silently mislabel the result. The
groups become a `CategoricalPartition` over their labels, under `dimension`, so
a matrix built on an `AgePartition` comes back with labels such as `"[0,18)"`
and is no longer accepted by `⊕` alongside the original.

Duplicate group labels are rejected — in a composite they mean a boundary group
was not exposed on both legs, so it was copied instead of glued.
"""
function ContactMatrix(acs::ContactMatrixACSet{V,L,P}, semantics::UnitSemantics;
                       dimension::Symbol=:group) where {V<:Real,L,P<:Real}
    for attr in (:Value, :Name, :Pop)
        nparts(acs, attr) == 0 || throw(ArgumentError(
            "ContactMatrix: ACSet has free $attr variables; attributes must be " *
            "concrete values before a matrix can be read out"))
    end

    n = nparts(acs, :G)
    n > 0 || throw(ArgumentError("ContactMatrix: ACSet has no groups"))

    labels = String[string(l) for l in subpart(acs, :gname)]
    allunique(labels) || throw(ArgumentError(
        "ContactMatrix: group labels must be unique, got $(labels); duplicates in " *
        "a composite mean a shared group was not exposed on both legs"))

    values, pops = subpart(acs, :value), subpart(acs, :pop)
    T = mapreduce(typeof, promote_type, values;
                  init=mapreduce(typeof, promote_type, pops; init=Union{}))
    M = zeros(T, n, n)
    for e in parts(acs, :E)
        i, j = subpart(acs, e, :row_group), subpart(acs, e, :col_group)
        (1 <= i <= n && 1 <= j <= n) || throw(ArgumentError(
            "ContactMatrix: entry $e has unset or out-of-range groups ($i, $j)"))
        M[i, j] += values[e]
    end

    ContactMatrix(M, CategoricalPartition(dimension, labels),
                  collect(T, pops), semantics)
end

ContactMatrix(sc::OpenContactMatrix, semantics::UnitSemantics; kwargs...) =
    ContactMatrix(apex(sc), semantics; kwargs...)

# ---------------------------------------------------------------------------
# Functorial data migration for coarsening
# ---------------------------------------------------------------------------

"""
    migrate_coarsen(acs::ContactSurveyACSet, f::PartitionMap)

Apply functorial data migration (Σ_f) to coarsen the age groups in a survey ACSet.

Postcomposes the participant- and contact-group assignment maps with `f`, leaving the
records and reporter links unchanged. For each group-labelled family `X → G`, this is
the dependent sum `Σ_f`; equivalently, under the discrete-family interpretation, it is
the left Kan extension along `f`, whose value at a coarse group is the coproduct of
the fine-group fibres mapping to it.

Unlike `coarsen`, this migration performs no averaging or population normalisation: it
simply relabels records through `f`. The map `f` need not be surjective; coarse groups
with empty fibres simply receive no records.

Here `Σ_f` denotes dependent sum along the group map in the slice `Set/G`. It is
distinct from Catlab's `SigmaMigration`, which performs data migration along a functor
between schemas. A universal-property characterization of the migration of the
complete `ContactSurveyACSet` has not yet been established.
"""
function migrate_coarsen(acs::ContactSurveyACSet, f::PartitionMap)
    fmap = _assignments(f)
    n_coarse = n_groups(f.codomain)

    coarsened = ContactSurveyACSet()
    add_parts!(coarsened, :G, n_coarse)

    n_fine = length(fmap)
    _checked_group(grp, kind, idx) = begin
        (grp isa Integer && 1 <= grp <= n_fine) || throw(ArgumentError(
            "migrate_coarsen: $kind $idx has unset or out-of-range group $grp; " *
            "rebuild the ACSet without skip_invalid before coarsening"))
        fmap[grp]
    end

    # Copy participants with coarsened groups
    n_p = nparts(acs, :P)
    add_parts!(coarsened, :P, n_p)
    for i in 1:n_p
        fine_grp = subpart(acs, i, :part_group)
        set_subpart!(coarsened, i, :part_group, _checked_group(fine_grp, "participant", i))
    end

    # Copy contacts with coarsened groups and same reporter links
    n_c = nparts(acs, :C)
    add_parts!(coarsened, :C, n_c)
    for k in 1:n_c
        set_subpart!(coarsened, k, :reporter, subpart(acs, k, :reporter))
        fine_grp = subpart(acs, k, :cnt_group)
        set_subpart!(coarsened, k, :cnt_group, _checked_group(fine_grp, "contact", k))
    end

    return coarsened
end

# ---------------------------------------------------------------------------
# UWD-based composition of settings
# ---------------------------------------------------------------------------

"""
    ContactSharer

An undirected open system wrapping a contact matrix for operadic composition.
Analogous to ProjectionSharer in CategoricalPopulationDynamics.jl.
"""
struct ContactSharer{T<:Real}
    n_groups::Int
    matrix::Matrix{T}
end

"""
    compose_uwd(diagram, sharers::Dict{Symbol, ContactSharer})

Compose contact matrices according to an undirected wiring diagram.

Each box in the UWD represents a contact setting (home, work, school, etc.)
whose interface is the shared age partition. Boxes are glued along the junctions
they share with the outer boundary; gluing contact matrices over a common age
junction is additive, so the composite is the sum of the boxes' matrices over
that boundary.

The diagram is checked for consistency with this additive semantics: every box
must expose exactly the boundary junctions (so all boxes share one interface),
no box may be wired to an internal junction, and every box must have a sharer of
matching size. Diagrams that violate these conditions (e.g. a box wired to an
internal junction, which denotes a contraction rather than a sum) are rejected.

# Example
```julia
diagram = @relation (age,) begin
    home(age)
    work(age)
    school(age)
end
sharers = Dict(:home => ContactSharer(M_home), :work => ContactSharer(M_work),
               :school => ContactSharer(M_school))
total_matrix = compose_uwd(diagram, sharers)
```
"""
function compose_uwd(diagram::AbstractUWD, sharers::Dict{Symbol, ContactSharer{T}}) where {T}
    n_boxes = nparts(diagram, :Box)
    n_boxes > 0 || throw(ArgumentError("compose_uwd: diagram has no boxes"))

    # Junctions exposed at the outer boundary; the composite lives over these.
    boundary = Set(subpart(diagram, :outer_junction))
    isempty(boundary) && throw(ArgumentError(
        "compose_uwd: diagram has no outer junctions to compose over"))

    box_names = subpart(diagram, :name)
    n = first(values(sharers)).n_groups
    K = zeros(T, n, n)

    for b in 1:n_boxes
        nm = Symbol(box_names[b])
        haskey(sharers, nm) || error("No sharer for box :$nm")
        sharer = sharers[nm]
        sharer.n_groups == n || throw(DimensionMismatch(
            "compose_uwd: box :$nm has $(sharer.n_groups) groups but expected $n"))

        ports = incident(diagram, b, :box)
        box_junctions = Set(subpart(diagram, p, :junction) for p in ports)
        box_junctions == boundary || throw(ArgumentError(
            "compose_uwd: box :$nm must expose exactly the boundary junctions for " *
            "additive composition; got junctions $(sort(collect(box_junctions))) " *
            "vs boundary $(sort(collect(boundary)))"))

        K .+= sharer.matrix
    end
    return K
end

ContactSharer(M::AbstractMatrix{T}) where {T<:Real} = ContactSharer{T}(size(M, 1), Matrix(M))
