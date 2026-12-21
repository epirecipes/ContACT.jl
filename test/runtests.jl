using Test
using ContACT
using CSV
using DataFrames
using LinearAlgebra
using Catlab
using Catlab.CategoricalAlgebra
using Catlab.Programs: @relation
using ForwardDiff
using ChainRulesCore: frule, rrule, NoTangent
import DifferentiationInterface as DI
import Enzyme, Mooncake, ReverseDiff

# Resolve ambiguity: use ContACT's operators explicitly
import ContACT: ⊕, ⊗, ↓, ↑, ⤊, ⊠, ▷, ↔, ρ, ×

# ---------------------------------------------------------------------------
# Test data: synthetic survey
# ---------------------------------------------------------------------------

# A partition type defined outside ContACT, for the equality and hash fallbacks.
struct ExternalPartition <: AbstractPartition{:age}
    labels::Vector{String}
end
ContACT.assign_participant_group(::ExternalPartition, row) = 1
ContACT.assign_contact_group(::ExternalPartition, row) = 1

function make_test_survey()
    # 10 participants, ages 5–70
    participants = DataFrame(
        part_id = 1:10,
        part_age = [5.0, 8.0, 15.0, 25.0, 30.0, 45.0, 50.0, 60.0, 70.0, 72.0],
        country = ["UK","UK","UK","UK","UK","DE","DE","DE","DE","DE"]
    )
    # Each participant makes some contacts
    contacts = DataFrame(
        part_id = [1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10],
        cnt_age = [6.0,25.0, 7.0,30.0, 14.0,40.0, 22.0,55.0, 28.0,65.0,
                   44.0,10.0, 48.0,20.0, 62.0,5.0, 68.0,35.0, 71.0,15.0]
    )
    ContactSurvey(participants, contacts)
end

# ---------------------------------------------------------------------------
@testset "ContACT.jl" begin
# ---------------------------------------------------------------------------

@testset "AgePartition" begin
    p = AgePartition([0, 18, 65])
    @test n_groups(p) == 3
    @test age_limits(p) == [0.0, 18.0, 65.0]
    @test age_labels(p) == ["[0,18)", "[18,65)", "65+"]
    @test age_limits(AgePartition([65, 0, 18])) == [0.0, 18.0, 65.0]

    # Custom labels
    p2 = AgePartition([0, 5, 18]; labels=["child", "youth", "adult"])
    @test age_labels(p2) == ["child", "youth", "adult"]
    @test_throws ArgumentError AgePartition([18, 0, 65]; labels=["adult", "child", "senior"])

    # Validation
    @test_throws ArgumentError AgePartition(Int[])
    @test_throws ArgumentError AgePartition([5, 5, 10])
    @test_throws ArgumentError AgePartition([-1, 0, 18])
    @test_throws ArgumentError AgePartition([0, Inf])
end

@testset "ContactSurvey" begin
    survey = make_test_survey()
    @test nrow(survey.participants) == 10
    @test nrow(survey.contacts) == 20

    # Filter by country
    uk = filter_survey(survey; country="UK")
    @test nrow(uk.participants) == 5
    @test all(uk.participants.country .== "UK")
    @test all(row -> row.part_id in Set(uk.participants.part_id), eachrow(uk.contacts))

    # Filter by function
    adults = filter_survey(survey; part_age = a -> a >= 18)
    @test all(adults.participants.part_age .>= 18)

    # Subset
    sub = subset_survey(survey, [1, 3, 5])
    @test nrow(sub.participants) == 3
end

@testset "General partitions" begin
    participants = DataFrame(
        part_id = 1:4,
        part_age = [8.0, 30.0, 12.0, 50.0],
        part_sex = ["F", "M", "F", "M"],
        part_region = ["North", "North", "South", "South"],
    )
    contacts = DataFrame(
        part_id = [1, 1, 2, 3, 4],
        cnt_age = [35.0, 7.0, 31.0, 10.0, 9.0],
        cnt_sex = ["M", "F", "M", "F", "F"],
        cnt_region = ["North", "South", "North", "South", "North"],
    )
    survey = ContactSurvey(participants, contacts)

    sex = CategoricalPartition(:sex;
        participant_col=:part_sex,
        contact_col=:cnt_sex,
        levels=["F", "M"],
        labels=["female", "male"],
    )
    @test dimension(sex) == :sex
    @test group_labels(sex) == ["female", "male"]

    cm_sex = survey ▷ sex
    @test matrix(cm_sex) ≈ [1.0 0.5; 0.5 0.5]
    @test population(cm_sex) == [2.0, 2.0]
    @test group_labels(cm_sex) == ["female", "male"]
    @test_throws ArgumentError age_limits(cm_sex)

    all_sex = CategoricalPartition(:sex;
        participant_col=:part_sex,
        contact_col=:cnt_sex,
        levels=["all"],
    )
    f_all = PartitionMap(sex, all_sex, Dict("F" => "all", "M" => "all"))
    cm_all = cm_sex ↓ f_all
    @test n_groups(cm_all) == 1
    @test population(cm_all) == [4.0]
    @test matrix(cm_all) ≈ [1.25;;]

    region = CategoricalPartition(:region;
        participant_col=:part_region,
        contact_col=:cnt_region,
        levels=["North", "South"],
    )
    sex_region = sex × region
    @test dimension(sex_region) == (:sex, :region)
    @test group_labels(sex_region) == ["female:North", "female:South", "male:North", "male:South"]

    cm_product = survey ▷ sex_region
    @test n_groups(cm_product) == 4
    @test size(matrix(cm_product)) == (4, 4)
    @test population(cm_product) == [1.0, 1.0, 1.0, 1.0]
    @test_throws ArgumentError age_limits(cm_product)

    @test_throws ArgumentError survey ▷ CategoricalPartition(:occupation;
        participant_col=:part_occupation,
        contact_col=:cnt_occupation,
        levels=["worker"],
    )
end

@testset "Source-stratified matrices" begin
    participants = DataFrame(
        part_id = 1:4,
        part_age = [10.0, 10.0, 30.0, 30.0],
        part_sep = ["low", "high", "low", "high"],
        part_edu = ["low", "low", "high", "high"],
        weight = [2.0, 1.0, 1.0, 1.0],
    )
    contacts = DataFrame(
        part_id = [1, 1, 2, 3, 3, 4, 4],
        cnt_age = [10.0, 30.0, 10.0, 30.0, 30.0, 10.0, 30.0],
    )
    survey = ContactSurvey(participants, contacts)

    age = AgePartition([0, 18]; labels=["child", "adult"])
    sep = CategoricalPartition(:sep;
        participant_col=:part_sep,
        contact_col=:cnt_sep,
        levels=["low", "high"],
    )
    edu = CategoricalPartition(:edu;
        participant_col=:part_edu,
        contact_col=:cnt_edu,
        levels=["low", "high"],
    )
    source = age × sep × edu

    partial = compute_source_stratified_matrix(survey, age, source)
    @test partial isa SourceStratifiedContactMatrix
    @test size(partial) == (2, 8)
    @test target_partition(partial) == age
    @test source_partition(partial) == source
    @test n_target_groups(partial) == 2
    @test n_source_groups(partial) == 8
    @test target_group_labels(partial) == ["child", "adult"]
    @test source_group_labels(partial)[1:4] == [
        "child:low:low", "child:low:high", "child:high:low", "child:high:high"
    ]
    @test population(partial) ≈ [1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0]
    @test matrix(partial) ≈ [
        1.0 0.0 1.0 0.0 0.0 0.0 0.0 1.0;
        1.0 0.0 0.0 0.0 0.0 2.0 0.0 1.0
    ]
    @test source_total_contacts(partial) ≈ matrix(partial) * Diagonal(population(partial))

    weighted = compute_source_stratified_matrix(survey, age, source; weights=:weight)
    @test population(weighted) ≈ [2.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0]
    @test matrix(weighted) ≈ matrix(partial)

    provided_pop = [10.0, 0.0, 8.0, 0.0, 0.0, 12.0, 0.0, 9.0]
    with_pop = compute_source_stratified_matrix(survey, age, source; population=provided_pop)
    @test population(with_pop) == provided_pop

    @test_throws DimensionMismatch SourceStratifiedContactMatrix(
        zeros(2, 7), age, source, provided_pop
    )
    @test_throws DimensionMismatch SourceStratifiedContactMatrix(
        zeros(2, 8), age, source, provided_pop[1:7]
    )
    @test_throws ArgumentError compute_source_stratified_matrix(
        survey, age, source; weights=:missing_weight
    )

    source_to_age = PartitionMap(source, age)
    age_source = coarsen_sources(partial, source_to_age)
    @test target_partition(age_source) == age
    @test source_partition(age_source) == age
    @test population(age_source) ≈ [2.0, 2.0]
    @test matrix(age_source) ≈ [1.0 0.5; 0.5 1.5]

    base = ContactMatrix([2.0 1.0; 1.0 3.0], age, [2.0, 2.0])
    aligned = align_source_stratified_matrix(partial, base, source_to_age)
    @test matrix(coarsen_sources(aligned, source_to_age)) ≈ matrix(base)
    @test source_total_contacts(aligned) ≈ 2 .* source_total_contacts(partial)

    @test_throws ArgumentError align_source_stratified_matrix(
        partial,
        ContactMatrix([2.0 1.0; 1.0 3.0], age, [3.0, 1.0]),
        source_to_age,
    )
    @test_throws ArgumentError align_source_stratified_matrix(
        partial,
        ContactMatrix([2.0 2.0; 0.0 3.0], age, [2.0, 2.0]),
        source_to_age,
    )
    @test_throws ArgumentError align_source_stratified_matrix(
        SourceStratifiedContactMatrix(zeros(2, 8), age, source, population(partial)),
        base,
        source_to_age,
    )

    constrained = ConstrainedGeneralizedLift(aligned; source_map=source_to_age)
    @test full_partition(constrained) == source
    @test intermediate_matrix(constrained) == aligned
    @test source_map(constrained) == source_to_age
    @test structural_zeros(constrained) == (population(aligned) .== 0)

    @test_throws DimensionMismatch ConstrainedGeneralizedLift(
        aligned; source_map=source_to_age, structural_zeros=[false, true]
    )
    @test_throws ArgumentError ConstrainedGeneralizedLift(
        aligned; source_map=source_to_age, structural_zeros=trues(8)
    )

    full = base ⊠ constrained
    @test full isa ContactMatrix
    @test full.partition == source
    @test population(full) ≈ population(aligned)
    @test matrix(full ↓ age) ≈ matrix(base)
    @test matrix(base ↑ constrained) ≈ matrix(full)
    @test matrix(constrained_generalize(base, constrained)) ≈ matrix(full)

    full_counts = matrix(full) * Diagonal(population(full))
    @test full_counts ≈ transpose(full_counts)
    aligned_counts = source_total_contacts(aligned)
    fmap = collect(source_to_age.mapping)
    reconstructed_intermediate = zeros(size(aligned_counts))
    for source_group in axes(full_counts, 2)
        for target_group in axes(full_counts, 1)
            reconstructed_intermediate[fmap[target_group], source_group] +=
                full_counts[target_group, source_group]
        end
    end
    @test reconstructed_intermediate ≈ aligned_counts

    for group in findall(structural_zeros(constrained))
        @test all(iszero, full_counts[:, group])
        @test all(iszero, full_counts[group, :])
    end
end

@testset "constrained lift: non-contiguous map preserves each aligned marginal" begin
    # Fine groups 1 and 3 belong to base group 1, and 2 and 4 to base group 2, so
    # each fibre's fine groups are not adjacent. The intermediate counts A already
    # sum over each source fibre to the base total contacts C, so alignment leaves A
    # unchanged and every expected value below can be computed by hand.
    base_partition = AgePartition([0, 18])
    fine = CategoricalPartition(:grp; levels=["a", "b", "c", "d"])
    p = [1, 2, 1, 2]
    f = PartitionMap(fine, base_partition, p)

    C = [6.0 3.0; 3.0 8.0]
    base_pop = [10.0, 20.0]
    base = ContactMatrix(C ./ transpose(base_pop), base_partition, base_pop)

    A = [2.0 1.0 4.0 2.0;
         2.0 3.0 1.0 5.0]
    fine_pop = [4.0, 5.0, 6.0, 15.0]
    partial = SourceStratifiedContactMatrix(A ./ transpose(fine_pop),
                                            base_partition, fine, fine_pop)

    full = base ⊠ ConstrainedGeneralizedLift(partial; source_map=f)
    @test population(full) ≈ fine_pop rtol=1e-12
    T = matrix(full) * Diagonal(population(full))

    # Each entry is A[p(v), u] * A[p(u), v] / C[p(u), p(v)].
    expected = [2/3  2/3  4/3  4/3;
                2/3  9/8  1/3  15/8;
                4/3  1/3  8/3  2/3;
                4/3  15/8 2/3  25/8]
    @test T ≈ expected rtol=1e-12

    # Summing T over the fine groups of base group a gives back A[a, v], for every
    # base group a and fine group v.
    for a in 1:2, v in 1:4
        @test sum(T[u, v] for u in 1:4 if p[u] == a) ≈ A[a, v] rtol=1e-12
    end

    @test T ≈ transpose(T) rtol=1e-12
    @test matrix(full ↓ f) ≈ matrix(base) rtol=1e-12
end

@testset "constrained lift: a positive base total with no observed contacts is rejected" begin
    # Base groups 1 and 2 share a total of d contacts. Zeroing row `target` of the
    # intermediate over the source groups in base group `source` leaves that block
    # unobserved while its mirror block is observed.
    base_partition = AgePartition([0, 18])
    fine = CategoricalPartition(:grp; levels=["a", "b", "c", "d"])
    p = [1, 2, 1, 2]
    f = PartitionMap(fine, base_partition, p)
    base_pop = [10.0, 20.0]
    fine_pop = [4.0, 5.0, 6.0, 15.0]
    base(d) = ContactMatrix([6.0 d; d 8.0] ./ transpose(base_pop), base_partition, base_pop)
    function partial(target, source)
        A = [2.0 1.0 4.0 2.0;
             2.0 3.0 1.0 5.0]
        A[target, p .== source] .= 0.0
        SourceStratifiedContactMatrix(A ./ transpose(fine_pop), base_partition, fine, fine_pop)
    end

    # A total of 5e-9 was once left at zero on the unobserved side only, which made the
    # source-coarsened totals asymmetric and lost those contacts. It is now rejected,
    # in both orientations, as a larger total already was.
    for (target, source) in ((1, 2), (2, 1)), d in (5e-9, 1.0)
        @test_throws ArgumentError align_source_stratified_matrix(partial(target, source), base(d), f)
        @test_throws ArgumentError base(d) ⊠ ConstrainedGeneralizedLift(partial(target, source); source_map=f)
    end

    # A zero base total needs no observed contacts; alignment zeroes the observed
    # mirror block, and coarsening the lift returns the base exactly.
    for (target, source) in ((1, 2), (2, 1))
        full = base(0.0) ⊠ ConstrainedGeneralizedLift(partial(target, source); source_map=f)
        @test matrix(full ↓ f) ≈ matrix(base(0.0)) rtol=1e-12 atol=1e-15
        T = matrix(full) * Diagonal(population(full))
        @test T ≈ transpose(T) rtol=1e-12
    end
end

@testset "constrained lift: the positional constructor validates like the keyword one" begin
    base_partition = AgePartition([0, 18])
    fine = CategoricalPartition(:grp; levels=["a", "b", "c", "d"])
    f = PartitionMap(fine, base_partition, [1, 2, 1, 2])
    A = [2.0 1.0 4.0 2.0;
         2.0 3.0 1.0 5.0]
    fine_pop = [4.0, 5.0, 6.0, 15.0]
    partial = SourceStratifiedContactMatrix(A ./ transpose(fine_pop), base_partition, fine, fine_pop)
    other = CategoricalPartition(:x; levels=["p", "q"])

    # A Vector{Bool} mask matches the struct's field type, so these calls used to reach
    # the default constructor and skip every check.
    @test_throws DimensionMismatch ConstrainedGeneralizedLift(fine, partial, f, [false])
    @test_throws ArgumentError ConstrainedGeneralizedLift(fine, partial, f, [true, false, false, false])
    @test_throws ArgumentError ConstrainedGeneralizedLift(base_partition, partial, f, fill(false, 4))
    @test_throws ArgumentError ConstrainedGeneralizedLift(
        fine, partial, PartitionMap(fine, other, [1, 2, 1, 2]), fill(false, 4))
    @test_throws ArgumentError ConstrainedGeneralizedLift(
        fine, partial, PartitionMap(base_partition, base_partition, [1, 2]), fill(false, 4))

    # A valid positional call gives the same lift as the keyword call, and accepts a
    # BitVector mask.
    keyword = ConstrainedGeneralizedLift(partial; source_map=f)
    for mask in (fill(false, 4), falses(4))
        positional = ConstrainedGeneralizedLift(fine, partial, f, mask)
        @test positional isa ConstrainedGeneralizedLift
        @test structural_zeros(positional) == structural_zeros(keyword)
        @test source_map(positional) == source_map(keyword)
    end

    # The lift keeps its own copy of the mask.
    mask = fill(false, 4)
    spec = ConstrainedGeneralizedLift(fine, partial, f, mask)
    mask[1] = true
    @test structural_zeros(spec) == fill(false, 4)
end

@testset "Parameterized constrained lift (q-parameters)" begin
    # Setup: 2 age groups × 2 SEP groups
    age = AgePartition([0, 18]; labels=["child", "adult"])
    sep = CategoricalPartition(:sep;
        participant_col=:part_sep,
        contact_col=:cnt_sep,
        levels=["low", "high"],
    )
    prod = age × sep
    # 4 groups: (child,low), (child,high), (adult,low), (adult,high)
    prod_pop = [100.0, 100.0, 150.0, 150.0]

    # Build a source-stratified intermediate: 2 target (age) × 4 source (age×sep)
    # Mean contacts reported by each source group into each target age group
    interm_M = [3.0 2.0 1.0 1.5;   # child contacted by (child,low), (child,high), (adult,low), (adult,high)
                1.5 1.0 2.5 2.0]   # adult contacted by ...
    interm = SourceStratifiedContactMatrix(interm_M, age, prod, prod_pop)

    # Reciprocal base matrix over age
    base_pop = [200.0, 300.0]
    base_M = [5.0 2.5; 2.5 4.5]
    base_counts = base_M * Diagonal(base_pop)
    # Ensure reciprocal: symmetrize total contacts
    base_counts_sym = (base_counts + base_counts') / 2
    base_M_sym = base_counts_sym * Diagonal(1.0 ./ base_pop)
    base = ContactMatrix(base_M_sym, age, base_pop)

    source_to_age = PartitionMap(prod, age)
    spec = ConstrainedGeneralizedLift(interm; source_map=source_to_age)

    @testset "q=0 matches proportionate solver" begin
        params = BlockAssortativityParams(q=Dict(:sep => 0.0))
        pspec = ParameterizedConstrainedLift(spec; default_params=params)
        result_q0 = constrained_generalize(base, pspec)
        result_prop = constrained_generalize(base, spec)
        @test matrix(result_q0) ≈ matrix(result_prop)
    end

    @testset "assortative q > 0 increases same-SEP contacts" begin
        params = BlockAssortativityParams(q=Dict(:sep => 0.5))
        pspec = ParameterizedConstrainedLift(spec; default_params=params)
        result_assort = constrained_generalize(base, pspec)
        result_prop = constrained_generalize(base, spec)
        # Assortativity index for SEP should be higher
        ai_assort = assortativity_index(result_assort, :sep)
        ai_prop = assortativity_index(result_prop, :sep)
        @test ai_assort > ai_prop
    end

    @testset "disassortative q < 0 decreases same-SEP contacts" begin
        params = BlockAssortativityParams(q=Dict(:sep => -0.5))
        pspec = ParameterizedConstrainedLift(spec; default_params=params)
        result_dis = constrained_generalize(base, pspec)
        result_prop = constrained_generalize(base, spec)
        ai_dis = assortativity_index(result_dis, :sep)
        ai_prop = assortativity_index(result_prop, :sep)
        @test ai_dis < ai_prop
    end

    @testset "coarsening invariant preserved" begin
        params = BlockAssortativityParams(q=Dict(:sep => 0.3))
        pspec = ParameterizedConstrainedLift(spec; default_params=params)
        result = constrained_generalize(base, pspec)
        @test matrix(result ↓ age) ≈ matrix(base) atol=1e-10
    end

    @testset "reciprocity preserved" begin
        params = BlockAssortativityParams(q=Dict(:sep => 0.4))
        pspec = ParameterizedConstrainedLift(spec; default_params=params)
        result = constrained_generalize(base, pspec)
        C = matrix(result) * Diagonal(population(result))
        @test C ≈ C' atol=1e-10
    end

    @testset "operator dispatch" begin
        params = BlockAssortativityParams(q=Dict(:sep => 0.2))
        pspec = ParameterizedConstrainedLift(spec; default_params=params)
        @test matrix(base ⊠ pspec) ≈ matrix(constrained_generalize(base, pspec))
        @test matrix(base ↑ pspec) ≈ matrix(constrained_generalize(base, pspec))
    end

    @testset "is_feasible" begin
        feasible_params = BlockAssortativityParams(q=Dict(:sep => 0.3))
        pspec_f = ParameterizedConstrainedLift(spec; default_params=feasible_params)
        @test is_feasible(base, pspec_f) == true

        # q is constrained to [-1, 1]. Every interior value is feasible here —
        # even q=0.99 leaves a strictly positive minimum entry — while both
        # endpoints fail, because the transport cannot then be balanced against
        # the base marginals.
        near_params = BlockAssortativityParams(q=Dict(:sep => 0.99))
        pspec_n = ParameterizedConstrainedLift(spec; default_params=near_params)
        @test is_feasible(base, pspec_n) == true
        @test minimum(matrix(constrained_generalize(base, pspec_n))) > 0

        for q_end in (1.0, -1.0)
            pspec_e = ParameterizedConstrainedLift(spec;
                default_params=BlockAssortativityParams(q=Dict(:sep => q_end)))
            @test is_feasible(base, pspec_e) == false
            @test_throws ArgumentError constrained_generalize(base, pspec_e)
        end
    end

    @testset "sample_constrained_lifts" begin
        using Random
        rng = Random.MersenneTwister(42)
        samples = sample_constrained_lifts(base, spec, 5;
            dimensions=[:sep], bounds=(-0.5, 0.5), rng=rng)
        # Every |q| < 1 is feasible for this base/spec (see "is_feasible" above), and
        # (-0.5, 0.5) is strictly interior, so every draw is accepted regardless of seed.
        @test length(samples) == 5
        for (params, cm) in samples
            @test cm isa ContactMatrix
            @test all(matrix(cm) .>= -1e-10)
            # Coarsening invariant
            @test matrix(cm ↓ age) ≈ matrix(base) atol=1e-10
        end
    end

    @testset "per-block params" begin
        block_params = Dict(
            (1, 1) => BlockAssortativityParams(q=Dict(:sep => 0.5)),
            (2, 2) => BlockAssortativityParams(q=Dict(:sep => -0.3)),
        )
        pspec = ParameterizedConstrainedLift(spec;
            block_params=block_params,
            default_params=BlockAssortativityParams(q=Dict(:sep => 0.0)))
        result = constrained_generalize(base, pspec)
        @test result isa ContactMatrix
        @test matrix(result ↓ age) ≈ matrix(base) atol=1e-10
    end

    @testset "QParameterSpace" begin
        space = QParameterSpace(base, spec; dimensions=[:sep])
        # 2 age groups → 3 blocks: (1,1), (1,2), (2,2); 1 dimension each
        @test space.n_params == 3
        @test length(space.block_keys) == 3
        @test space.dimensions == [:sep]

        # Round-trip vector ↔ block_params
        θ = [0.1, 0.2, -0.3]
        bp = ContACT._vector_to_block_params(space, θ)
        @test bp[(1,1)].q[:sep] ≈ 0.1
        @test bp[(1,2)].q[:sep] ≈ 0.2
        @test bp[(2,2)].q[:sep] ≈ -0.3

        θ_back = ContACT._block_params_to_vector(space, bp)
        @test θ_back ≈ θ
    end

    @testset "sample_perblock_lifts" begin
        using Random
        rng = Random.MersenneTwister(123)
        samples = sample_perblock_lifts(base, spec, 3;
            dimensions=[:sep], bounds=(-0.4, 0.4), rng=rng)
        # Same reasoning as sample_constrained_lifts above: (-0.4, 0.4) is strictly
        # interior to the feasible range, so every draw is accepted regardless of seed.
        @test length(samples) == 3
        for (bp, cm) in samples
            @test cm isa ContactMatrix
            @test all(matrix(cm) .>= -1e-10)
            @test matrix(cm ↓ age) ≈ matrix(base) atol=1e-10
            # Verify it's truly per-block: different blocks can have different q
            @test bp isa Dict{Tuple{Int,Int},BlockAssortativityParams}
        end
    end

    @testset "mcmc_constrained_lifts" begin
        using Random
        rng = Random.MersenneTwister(99)

        # Uniform (flat prior) MCMC
        result = mcmc_constrained_lifts(base, spec, 10;
            dimensions=[:sep], bounds=(-0.4, 0.4),
            proposal_scale=0.05, burnin=20, thin=1, rng=rng)
        @test result isa MCMCResult
        @test length(result.chain) == 10
        @test length(result.matrices) == 10
        @test length(result.log_densities) == 10
        @test 0.0 <= result.acceptance_rate <= 1.0
        @test result.space.n_params == 3

        # All samples preserve invariants
        for cm in result.matrices
            @test all(matrix(cm) .>= -1e-10)
            @test matrix(cm ↓ age) ≈ matrix(base) atol=1e-10
        end

        # Omitting log_density means a flat target, recorded as zero throughout.
        @test all(iszero, result.log_densities)

        # A chain run against a log-density records, for each sample, the density
        # of the state it actually stored. Both are exact: the recorded value is
        # the one computed during the step, and the stored parameters regenerate
        # the stored matrix.
        log_dens = (cm, _) -> assortativity_index(cm, :sep)
        result_targeted = mcmc_constrained_lifts(base, spec, 10;
            dimensions=[:sep], bounds=(-0.4, 0.4),
            log_density=log_dens,
            proposal_scale=0.05, burnin=20, thin=1, rng=Random.MersenneTwister(77))
        @test length(result_targeted.chain) == 10
        for k in 1:10
            cm, bp = result_targeted.matrices[k], result_targeted.chain[k]
            @test result_targeted.log_densities[k] == log_dens(cm, bp)
            regenerated = constrained_generalize(base,
                ParameterizedConstrainedLift(spec; block_params=bp))
            @test matrix(regenerated) == matrix(cm)
            @test all(matrix(cm) .>= -1e-10)
            @test matrix(cm ↓ age) ≈ matrix(base) atol=1e-10
        end

        # A constant density gives every proposal an acceptance ratio of 1, which
        # is what omitting log_density does. On a shared seed the two chains are
        # therefore identical step for step.
        for c in (0.0, 3.7, -12.5)
            r_flat = mcmc_constrained_lifts(base, spec, 10;
                dimensions=[:sep], bounds=(-0.4, 0.4),
                proposal_scale=0.05, burnin=20, thin=1, rng=Random.MersenneTwister(4))
            r_const = mcmc_constrained_lifts(base, spec, 10;
                dimensions=[:sep], bounds=(-0.4, 0.4), log_density=(cm, bp) -> c,
                proposal_scale=0.05, burnin=20, thin=1, rng=Random.MersenneTwister(4))
            @test all(matrix(r_const.matrices[k]) == matrix(r_flat.matrices[k]) for k in 1:10)
            @test r_const.acceptance_rate == r_flat.acceptance_rate
            @test all(==(c), r_const.log_densities)
        end
    end
end

@testset "ContactMatrix construction" begin
    p = AgePartition([0, 18, 65])
    M = [2.0 1.0 0.5; 1.5 3.0 1.0; 0.3 0.8 1.5]
    pop = [1000.0, 3000.0, 500.0]
    cm = ContactMatrix(M, p, pop)

    @test n_groups(cm) == 3
    @test matrix(cm) == M
    @test population(cm) == pop
    @test cm.semantics isa MeanContacts

    # Dimension mismatch
    @test_throws DimensionMismatch ContactMatrix(M, AgePartition([0, 10]), pop)
    @test_throws DimensionMismatch ContactMatrix(M, p, [1.0, 2.0])

    # Value validation
    @test_throws ArgumentError ContactMatrix([-1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0], p, pop)
    @test_throws ArgumentError ContactMatrix([NaN 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0], p, pop)
    @test_throws ArgumentError ContactMatrix(M, p, [1000.0, -1.0, 500.0])
    @test_throws ArgumentError ContactMatrix(M, p, [1000.0, Inf, 500.0])
end

@testset "compute_matrix (▷)" begin
    survey = make_test_survey()
    partition = AgePartition([0, 18, 65])
    cm = compute_matrix(survey, partition)

    @test n_groups(cm) == 3
    @test size(matrix(cm)) == (3, 3)
    # All entries should be non-negative
    @test all(matrix(cm) .>= 0)
    # Should have some contacts in each group
    @test sum(matrix(cm)) > 0

    weighted_participants = DataFrame(part_id=[1, 2], part_age=[5.0, 25.0], weight=[2.0, 1.0])
    weighted_contacts = DataFrame(part_id=[1, 1, 2], cnt_age=[5.0, 25.0, 25.0])
    weighted = ContactSurvey(weighted_participants, weighted_contacts)
    weighted_cm = compute_matrix(weighted, AgePartition([0, 18]); weights=:weight)
    @test matrix(weighted_cm) ≈ [1.0 0.0; 1.0 1.0]
    @test_throws ArgumentError compute_matrix(weighted, AgePartition([0, 18]); weights=:missing_weight)
    weighted_participants.bad_weight = [1.0, -1.0]
    @test_throws ArgumentError compute_matrix(
        ContactSurvey(weighted_participants, weighted_contacts),
        AgePartition([0, 18]);
        weights=:bad_weight,
    )
end

@testset "▷ then ↓ versus ▷ at the coarse partition" begin
    # compute_matrix divides by weighted participant mass W, coarsen weights by
    # population N. The two routes are guaranteed to give the same matrix when
    # N_j = λ_J·W_j with λ_J > 0 within each coarse participant/source fibre J
    # (src/functor.jl); a particular survey may agree without it.
    survey = make_test_survey()
    fine = AgePartition([0, 18, 45, 65])
    coarse = AgePartition([0, 45])
    f = PartitionMap(fine, coarse, [1, 1, 2, 2])

    W = population(compute_matrix(survey, fine))   # the empirical participant mass
    @test W == [3.0, 2.0, 3.0, 2.0]
    direct = compute_matrix(survey, coarse)
    @test matrix(direct) ≈ [1.6 1.2; 0.4 0.8]

    # population=nothing attaches W itself, so λ_J = 1 in both fibres
    via_empirical = compute_matrix(survey, fine) ↓ f
    @test matrix(via_empirical) ≈ matrix(direct) atol=1e-12 rtol=1e-12
    @test population(via_empirical) == population(direct)

    # an external population calibrated per fibre, with a different λ in each
    calibrated = [1000W[1], 1000W[2], 400W[3], 400W[4]]
    via_calibrated = compute_matrix(survey, fine; population=calibrated) ↓ f
    @test matrix(via_calibrated) ≈ matrix(direct) atol=1e-12 rtol=1e-12
    @test population(via_calibrated) ≈ [sum(calibrated[1:2]), sum(calibrated[3:4])]

    # Matrix agreement does not carry the attached population: direct's is the
    # participant mass. Supplying f_*N to the direct build agrees on the whole object.
    @test !isapprox(population(via_calibrated), population(direct))
    direct_pushforward = compute_matrix(survey, coarse;
        population=[sum(calibrated[1:2]), sum(calibrated[3:4])])
    @test matrix(via_calibrated) ≈ matrix(direct_pushforward) atol=1e-12 rtol=1e-12
    @test population(via_calibrated) == population(direct_pushforward)

    # an uncalibrated external population: the two routes estimate different things
    uncalibrated = [4000.0, 1000.0, 900.0, 1000.0]
    via_uncalibrated = compute_matrix(survey, fine; population=uncalibrated) ↓ f
    @test matrix(via_uncalibrated) ≈ [1.8 22/19; 0.2 16/19] atol=1e-12 rtol=1e-12
    @test maximum(abs.(matrix(via_uncalibrated) .- matrix(direct))) ≈ 0.2 atol=1e-12

    # Only within-fibre ratios enter coarsen, so coarsen(M, k·N) == coarsen(M, N) for
    # k > 0 — exactly in real arithmetic. That is the "λ_J cancels" half of the
    # condition, seen from the side where calibration fails.
    for s in (1.0e-6, 3.7, 1.0e9)
        scaled = compute_matrix(survey, fine; population=s .* uncalibrated) ↓ f
        @test matrix(scaled) ≈ matrix(via_uncalibrated) atol=1e-12 rtol=1e-12
    end

    # The condition is per-fibre: calibrating only the second fibre leaves that coarse
    # source column exact while the first differs.
    one_fibre = [4000.0, 1000.0, 400W[3], 400W[4]]
    via_one_fibre = compute_matrix(survey, fine; population=one_fibre) ↓ f
    @test matrix(via_one_fibre)[:, 2] == matrix(direct)[:, 2]
    @test !isapprox(matrix(via_one_fibre)[:, 1], matrix(direct)[:, 1])
    @test maximum(abs.(matrix(via_one_fibre)[:, 1] .- matrix(direct)[:, 1])) ≈ 0.2 atol=1e-12

    # λ_J = 0 satisfies the proportionality equation verbatim, which is why the
    # condition carries a separate λ_J > 0 clause: coarsen's zero-population branch
    # (src/coarsening.jl) zeroes that coarse source column while the direct build's is
    # nonzero. Without this case the clause is untested.
    zero_lambda = [0.0, 0.0, 400W[3], 400W[4]]
    via_zero = compute_matrix(survey, fine; population=zero_lambda) ↓ f
    @test all(iszero, matrix(via_zero)[:, 1])
    @test matrix(direct)[:, 1] ≈ [1.6, 0.4] atol=1e-12 rtol=1e-12
    @test maximum(abs.(matrix(via_zero) .- matrix(direct))) ≈ 1.6 atol=1e-12
    @test !any(isnan, matrix(via_zero))
    @test matrix(via_zero)[:, 2] == matrix(direct)[:, 2]   # failure stays in its fibre

    # A fibre carrying no participant mass needs no calibration: nonnegative weights
    # force every W_j = 0 there, so both routes have a zero source column whatever N
    # says. Group 5 (90+) has no participants in this survey.
    fine_e = AgePartition([0, 18, 45, 65, 90])
    coarse_e = AgePartition([0, 45, 90])
    g = PartitionMap(fine_e, coarse_e, [1, 1, 2, 2, 3])
    We = population(compute_matrix(survey, fine_e))
    @test We == [3.0, 2.0, 3.0, 2.0, 0.0]
    direct_e = compute_matrix(survey, coarse_e)
    @test all(iszero, matrix(direct_e)[:, 3])
    for N5 in (0.0, 999.0, 1.0e9)
        via_e = compute_matrix(survey, fine_e;
            population=[1000We[1], 1000We[2], 400We[3], 400We[4], N5]) ↓ g
        @test matrix(via_e) ≈ matrix(direct_e) atol=1e-12 rtol=1e-12
        @test all(iszero, matrix(via_e)[:, 3])
    end

    # Calibration is a condition on the *weighted* participant mass, so it has to be
    # checked against the weights actually supplied. These weights make the weighted
    # mass differ from the participant counts, which the cases above cannot detect
    # because there W is the count.
    parts = copy(survey.participants)
    parts.weight = [2.0, 2.0, 2.0, 0.5, 0.5, 3.0, 3.0, 3.0, 1.0, 1.0]
    wsurvey = ContactSurvey(parts, survey.contacts)
    Ww = population(compute_matrix(wsurvey, fine; weights=:weight))
    @test Ww == [6.0, 1.0, 9.0, 2.0]      # ≠ W = [3, 2, 3, 2]
    direct_w = compute_matrix(wsurvey, coarse; weights=:weight)

    # calibrated to the weighted mass, a different λ in each fibre: agreement
    N_cal = [2Ww[1], 2Ww[2], 7Ww[3], 7Ww[4]]
    via_cal = compute_matrix(wsurvey, fine; weights=:weight, population=N_cal) ↓ f
    @test matrix(via_cal) ≈ matrix(direct_w) atol=1e-12 rtol=1e-12
    direct_w_pushforward = compute_matrix(wsurvey, coarse; weights=:weight,
        population=[sum(N_cal[1:2]), sum(N_cal[3:4])])
    @test matrix(via_cal) ≈ matrix(direct_w_pushforward) atol=1e-12 rtol=1e-12
    @test population(via_cal) == population(direct_w_pushforward)

    # The misconception the docstring warns about: N calibrated to the participant
    # *counts* rather than to the weighted mass. No error is raised — coarsen uses the
    # supplied population proportions even though they disagree with the weights
    # compute_matrix used, so the fine means are combined with the wrong between-group
    # proportions. Here that lands exactly on the unweighted matrix because these
    # weights are constant within each fine group and therefore leave the fine means
    # unchanged; with weights varying within a group the result would instead be a
    # hybrid of weighted fine means and count-based between-group proportions.
    counts = [3.0, 2.0, 3.0, 2.0]
    @test counts == [3.0, 2.0, 3.0, 2.0]     # raw participant counts ...
    @test Ww == [6.0, 1.0, 9.0, 2.0]         # ... versus weighted participant mass
    @test counts != Ww
    N_miscal = [100counts[1], 100counts[2], 50counts[3], 50counts[4]]
    via_miscal = compute_matrix(wsurvey, fine; weights=:weight, population=N_miscal) ↓ f
    @test !isapprox(matrix(via_miscal), matrix(direct_w))
    @test maximum(abs.(matrix(via_miscal) .- matrix(direct_w))) ≈ 18/70 atol=1e-12
    @test matrix(via_miscal) ≈ matrix(direct) atol=1e-12 rtol=1e-12

    # Inside a fibre that carries participant mass, calibration forces N_j = 0 for a
    # fine group with no participants: that group adds nothing to the coarse contacts
    # but adds N_j to the coarse population. Group 5 (90+) is empty and merged into the
    # populated 45+ fibre, so a positive census count there scales that coarse source
    # column by (N_3 + N_4)/(N_3 + N_4 + N_5).
    h = PartitionMap(fine_e, coarse, [1, 1, 2, 2, 2])
    for N5 in (0.0, 600.0)
        Nh = [1000We[1], 1000We[2], 400We[3], 400We[4], N5]
        via_h = compute_matrix(survey, fine_e; population=Nh) ↓ h
        shrink = (Nh[3] + Nh[4]) / (Nh[3] + Nh[4] + N5)
        @test matrix(via_h)[:, 1] ≈ matrix(direct)[:, 1] atol=1e-12 rtol=1e-12
        @test matrix(via_h)[:, 2] ≈ shrink .* matrix(direct)[:, 2] atol=1e-12 rtol=1e-12
    end
    @test !isapprox(matrix(compute_matrix(survey, fine_e;
        population=[1000We[1], 1000We[2], 400We[3], 400We[4], 600.0]) ↓ h), matrix(direct))
end

@testset "▷ then ↓ needs a coarse partition that agrees with the map" begin
    # The calibration results (proofs/ContACTProofs/Survey.lean) assume each record's
    # coarse group is the image under the map of its fine group, and that the same
    # records are dropped at both partitions. An explicit PartitionMap is not checked
    # for this. In each case below it fails, and the two routes differ even with
    # population=nothing.
    quiet(f) = @test_logs min_level=Base.CoreLogging.Error f()

    # an explicit interval map that sends ages in [0, 5) to the coarse group [5, 18),
    # which the direct coarse build drops; the inferred map rejects this pair
    s1 = ContactSurvey(DataFrame(part_id=[1, 2], part_age=[2.0, 30.0]),
                       DataFrame(part_id=[1, 2], cnt_age=[2.0, 30.0]))
    fine1 = AgePartition([0, 5, 18]); coarse1 = AgePartition([5, 18])
    @test_throws ArgumentError PartitionMap(fine1, coarse1)
    f1 = PartitionMap(fine1, coarse1, [1, 1, 2])
    via1 = compute_matrix(s1, fine1) ↓ f1
    direct1 = quiet(() -> compute_matrix(s1, coarse1))
    @test matrix(via1) == [1.0 0.0; 0.0 1.0]
    @test matrix(direct1) == [0.0 0.0; 0.0 1.0]
    @test population(via1) == [1.0, 1.0] && population(direct1) == [0.0, 1.0]

    # a projection that marginalises a factor with a missing value: the participant
    # with no recorded sex is dropped at age × sex and kept at age
    s2 = ContactSurvey(
        DataFrame(part_id=[1, 2], part_age=[10.0, 30.0],
                  part_sex=Union{Missing,String}["f", missing]),
        DataFrame(part_id=[1, 2], cnt_age=[10.0, 30.0],
                  cnt_sex=Union{Missing,String}["f", "m"]))
    age = AgePartition([0, 18])
    agesex = ProductPartition((age, CategoricalPartition(:sex, ["f", "m"])))
    via2 = quiet(() -> compute_matrix(s2, agesex)) ↓ PartitionMap(agesex, age)
    direct2 = compute_matrix(s2, age)
    @test matrix(via2) == [1.0 0.0; 0.0 0.0]
    @test matrix(direct2) == [1.0 0.0; 0.0 1.0]

    # a categorical merge whose coarse level never appears in the raw data: the direct
    # coarse build finds no participant or contact in "ab" and drops every record
    s3 = ContactSurvey(DataFrame(part_id=[1, 2], part_eth=["a", "b"]),
                       DataFrame(part_id=[1, 2], cnt_eth=["a", "b"]))
    fine3 = CategoricalPartition(:eth, ["a", "b"];
        participant_col=:part_eth, contact_col=:cnt_eth)
    coarse3 = CategoricalPartition(:eth, ["ab"];
        participant_col=:part_eth, contact_col=:cnt_eth)
    f3 = PartitionMap(fine3, coarse3, Dict("a" => "ab", "b" => "ab"))
    via3 = compute_matrix(s3, fine3) ↓ f3
    direct3 = quiet(() -> compute_matrix(s3, coarse3))
    @test matrix(via3) == fill(1.0, 1, 1)
    @test matrix(direct3) == fill(0.0, 1, 1)
end

@testset "mapped partitions and assignment checks" begin
    quiet(f) = @test_logs min_level=Base.CoreLogging.Error f()

    # The three maps from the previous testset. In each, agrees_on and
    # validate_assignment reject the independently built coarse partition, and the
    # partition derived with mapped_partition gives the same matrix as ▷ then ↓.
    s1 = ContactSurvey(DataFrame(part_id=[1, 2], part_age=[2.0, 30.0]),
                       DataFrame(part_id=[1, 2], cnt_age=[2.0, 30.0]))
    f1 = PartitionMap(AgePartition([0, 5, 18]), AgePartition([5, 18]), [1, 1, 2])

    s2 = ContactSurvey(
        DataFrame(part_id=[1, 2], part_age=[10.0, 30.0],
                  part_sex=Union{Missing,String}["f", missing]),
        DataFrame(part_id=[1, 2], cnt_age=[10.0, 30.0],
                  cnt_sex=Union{Missing,String}["f", "m"]))
    age = AgePartition([0, 18])
    f2 = PartitionMap(ProductPartition((age, CategoricalPartition(:sex, ["f", "m"]))), age)

    s3 = ContactSurvey(DataFrame(part_id=[1, 2], part_eth=["a", "b"]),
                       DataFrame(part_id=[1, 2], cnt_eth=["a", "b"]))
    eth(levels) = CategoricalPartition(:eth, levels;
        participant_col=:part_eth, contact_col=:cnt_eth)
    f3 = PartitionMap(eth(["a", "b"]), eth(["ab"]), Dict("a" => "ab", "b" => "ab"))

    for (s, f, expected) in ((s1, f1, [1.0 0.0; 0.0 1.0]),
                             (s2, f2, [1.0 0.0; 0.0 0.0]),
                             (s3, f3, fill(1.0, 1, 1)))
        @test !agrees_on(s, f)
        @test_throws ArgumentError validate_assignment(s, f)

        m = mapped_partition(f)
        @test group_labels(m) == group_labels(f.codomain)
        @test dimension(m) == dimension(f.codomain)
        via = quiet(() -> compute_matrix(s, f.domain)) ↓ f
        direct = quiet(() -> compute_matrix(s, m))
        @test matrix(direct) ≈ expected atol=1e-12 rtol=1e-12
        @test matrix(via) ≈ matrix(direct) atol=1e-12 rtol=1e-12
        @test population(via) == population(direct)   # unit weights: integer sums

        # the same map, aimed at the derived partition, passes both checks
        g = PartitionMap(f.domain, m, collect(f.mapping))
        @test agrees_on(s, g)
        @test validate_assignment(s, g) === true
    end

    # The error names the first disagreeing record.
    err = try validate_assignment(s1, f1); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("participant row 1", err.msg)
    @test occursin("expected group 1 ([5,18)) from fine group 1 ([0,5))", err.msg)
    @test occursin("assigns no group", err.msg)

    # A contact is reported when every participant agrees ...
    s4 = ContactSurvey(DataFrame(part_id=[1], part_age=[30.0]),
                       DataFrame(part_id=[1, 1], cnt_age=[30.0, 2.0]))
    err4 = try validate_assignment(s4, f1); nothing catch e; e end
    @test occursin("contact row 2", err4.msg)
    # ... but not when its participant has no group, since ▷ drops it on both routes
    s5 = ContactSurvey(DataFrame(part_id=[1, 2], part_age=[30.0, missing]),
                       DataFrame(part_id=[1, 2], cnt_age=[30.0, 2.0]))
    @test agrees_on(s5, f1)

    # A pair that agrees: the calibration testset's partitions.
    survey = make_test_survey()
    fine = AgePartition([0, 18, 45, 65]); coarse = AgePartition([0, 45])
    @test agrees_on(survey, PartitionMap(fine, coarse, [1, 1, 2, 2]))
    @test validate_assignment(survey, PartitionMap(fine, coarse, [1, 1, 2, 2])) === true

    # Flattening: two steps and one step give equal partitions with equal hashes,
    # whether the second map starts from the derived partition or from its layout.
    a, b, c = eth(["a", "b", "c"]), eth(["ab", "c"]), eth(["abc"])
    f = PartitionMap(a, b, [1, 1, 2])
    g = PartitionMap(b, c, [1, 1])
    m = mapped_partition(f)
    one_step = mapped_partition(g ∘ f)
    from_layout = mapped_partition(m, g)
    from_derived = mapped_partition(PartitionMap(m, c, [1, 1]))
    @test from_layout == one_step
    @test from_derived == one_step
    @test hash(from_layout) == hash(one_step) == hash(from_derived)
    @test length(Set([one_step, from_layout, from_derived])) == 1
    @test from_layout.base === a && from_layout.index == [1, 1, 1]
    @test partition_map(from_layout).domain === a
    @test collect(partition_map(from_layout).mapping) == [1, 1, 1]
    @test_throws ArgumentError mapped_partition(m, PartitionMap(a, c, [1, 1, 1]))

    # A derived partition is never == to an ordinary one, ...
    @test m != b && b != m
    # ... and derived partitions compare the columns their fine partition reads,
    # though the fine partitions themselves compare equal without them.
    a_other = CategoricalPartition(:eth, ["a", "b", "c"];
        participant_col=:part_eth2, contact_col=:cnt_eth)
    @test a_other == a
    @test !same_assignment(a_other, a)
    @test mapped_partition(PartitionMap(a_other, b, [1, 1, 2])) != m

    # labels: replaced on request, compared by ==, checked for length
    relabelled = mapped_partition(f1; labels=["[0,18)", "18+"])
    @test group_labels(relabelled) == ["[0,18)", "18+"]
    @test relabelled != mapped_partition(f1)
    @test_throws ArgumentError mapped_partition(f1; labels=["only one"])

    # hash agrees with == on ordinary partitions too, including across limit types
    # and signed zeros
    @test AgePartition([0, 5]) == IntervalPartition{:age,Int}([0, 5])
    @test hash(AgePartition([0, 5])) == hash(IntervalPartition{:age,Int}([0, 5]))
    @test hash(AgePartition([-0.0, 5.0])) == hash(AgePartition([0.0, 5.0]))
    @test length(Set([AgePartition([0, 5]), AgePartition([0.0, 5.0]),
                      IntervalPartition{:age,Int}([0, 5])])) == 1

    # Signed zero, intervals: the constructor turns -0.0 into 0.0 and so does the record
    # lookup, so ==, hash, same_assignment and the assignment itself agree, and
    # [-0.0, 0.0] is rejected as a repeated limit.
    @test age_limits(AgePartition([-0.0, 5.0])) == [0.0, 5.0]
    @test ContACT.assign_group(AgePartition([-0.0, 5.0]), -0.0) == 1
    @test_throws ArgumentError AgePartition([-0.0, 0.0, 5.0])
    # Signed zero, categories: levels keep isequal semantics, as the lookup does, so
    # -0.0 and 0.0 are distinct levels and partitions differing in them are !=.
    zp = CategoricalPartition(:x, [0.0, 1.0]; labels=["zero", "one"])
    zm = CategoricalPartition(:x, [-0.0, 1.0]; labels=["zero", "one"])
    @test zp != zm && !same_assignment(zp, zm) && length(Set([zp, zm])) == 2
    @test ContACT.assign_group(zm, -0.0) == 1 && ContACT.assign_group(zp, -0.0) === nothing
    @test n_groups(CategoricalPartition(:x, [-0.0, 0.0])) == 2

    # Exactly equal limits of different numeric types hash alike.
    qa = IntervalPartition{:age,Rational{Int}}([0, 1//3]; labels=["a", "b"])
    qb = IntervalPartition{:age,Rational{BigInt}}([0, big(1)//3]; labels=["a", "b"])
    @test qa == qb && hash(qa) == hash(qb) && length(Set([qa, qb])) == 1

    # PartitionMap copies the vector it is given, and compares by its groups; lifting
    # maps to mapped partitions respects composition.
    v = [1, 1, 2]
    fv = PartitionMap(a, b, v)
    v[1] = 99
    @test collect(fv.mapping) == [1, 1, 2]
    @test fv == PartitionMap(a, b, [1, 1, 2]) && hash(fv) == hash(PartitionMap(a, b, [1, 1, 2]))
    @test fv != PartitionMap(a, b, [1, 2, 2])
    @test partition_map(mapped_partition(f)) == PartitionMap(a, b, [1, 1, 2])
    lift_g = mapped_partition_map(PartitionMap(mapped_partition(f), c, [1, 1]))
    @test lift_g ∘ mapped_partition_map(f) == PartitionMap(a, lift_g.codomain, [1, 1, 1])
    @test lift_g.codomain == mapped_partition(g ∘ f)

    # A partition type defined outside ContACT is equal to itself and hashes, and so is
    # a mapped partition built on it.
    ext = ExternalPartition(["all"])
    @test ext == ext && hash(ext) == hash(ext) && ext != AgePartition([0])
    m_ext = mapped_partition(PartitionMap(ext, AgePartition([0]), [1]))
    @test m_ext == m_ext && length(Set([m_ext, m_ext])) == 1


    # A record that cannot be assigned makes agrees_on throw, as compute_matrix does,
    # even when its participant has no group and so it would not be compared.
    s_bad = ContactSurvey(DataFrame(part_id=[1, 2], part_age=[30.0, missing]),
                          DataFrame(part_id=[1, 2], cnt_age=Any[30.0, "unknown"]))
    f_id = PartitionMap(AgePartition([0, 18]), AgePartition([0, 18]), [1, 2])
    @test_throws MethodError compute_matrix(s_bad, f_id.domain)
    @test_throws MethodError agrees_on(s_bad, f_id)
    @test_throws MethodError validate_assignment(s_bad, f_id)

    # The constructor checks what mapped_partition guarantees.
    @test_throws ArgumentError MappedPartition(PartitionMap(a, b, [1, 1, 2]), ["only one"])
    @test_throws ArgumentError MappedPartition(PartitionMap(m, c, [1, 1]), ["abc"])
    @test_throws ArgumentError MappedPartition(PartitionMap(a, m, [1, 1, 2]), ["ab", "c"])
    bad_range = ContACT.PartitionMap{:eth,:eth,typeof(a),typeof(b)}(a, b, FinFunction([1, 1, 3], 3))
    @test_throws ArgumentError MappedPartition(bad_range, ["ab", "c"])
    bad_length = ContACT.PartitionMap{:eth,:eth,typeof(a),typeof(b)}(a, b, FinFunction([1, 1], 2))
    @test_throws ArgumentError MappedPartition(bad_length, ["ab", "c"])

    # mapped_partition_map aims f at the mapped partition, so the two routes give
    # matrices at the same partition that can be combined with ⊕; aiming the next map
    # at a mapped partition continues the chain.
    h1 = mapped_partition_map(f1)
    @test h1.codomain == mapped_partition(f1)
    via_h = compute_matrix(s1, f1.domain) ↓ h1
    direct_h = quiet(() -> compute_matrix(s1, h1.codomain))
    @test via_h.partition == direct_h.partition
    @test matrix(via_h ⊕ direct_h) ≈ 2 .* matrix(direct_h) atol=1e-12 rtol=1e-12
    @test_throws ArgumentError compute_matrix(s1, f1.domain) ↓ f1 ⊕ direct_h
    hb = mapped_partition_map(f)
    hc = mapped_partition_map(PartitionMap(hb.codomain, c, [1, 1]))
    survey_abc = ContactSurvey(
        DataFrame(part_id=[1, 2, 3], part_eth=["a", "b", "c"]),
        DataFrame(part_id=[1, 2, 3, 3], cnt_eth=["c", "a", "b", "c"]))
    step = (compute_matrix(survey_abc, a) ↓ hb) ↓ hc
    @test step.partition == mapped_partition(g ∘ f)
    @test matrix(step) ≈ matrix(compute_matrix(survey_abc, mapped_partition(g ∘ f))) atol=1e-12 rtol=1e-12
end

@testset "mapped partition agrees with ▷ then ↓ on a degenerate weighted survey" begin
    # A non-contiguous map [1, 2, 1, 2] with an empty third coarse group; a fine group
    # with a zero-weight participant, one with participants but no contacts reported
    # into it, one with contacts reported into it but no participants; missing groups on
    # both sides; weights from 1e-6 to 1e9.
    quiet(f) = @test_logs min_level=Base.CoreLogging.Error f()
    eth(levels) = CategoricalPartition(:eth, levels;
        participant_col=:part_eth, contact_col=:cnt_eth)
    fine = eth(["a", "b", "c", "d"])
    f = PartitionMap(fine, eth(["X", "Y", "Z"]), [1, 2, 1, 2])
    parts = DataFrame(part_id=1:6,
        part_eth=Union{Missing,String}["a", "a", "c", "d", missing, "c"],
        w=[1e9, 1e-6, 3.0, 0.0, 5.0, 2.5])
    cnts = DataFrame(part_id=[1, 1, 2, 3, 3, 4, 5, 6, 6, 1],
        cnt_eth=Union{Missing,String}["b", "a", "b", "a", "d", "a", "a", missing, "b", "a"])
    s = ContactSurvey(parts, cnts)
    h = mapped_partition_map(f)
    for wt in (nothing, :w)
        via = quiet(() -> compute_matrix(s, fine; weights=wt)) ↓ h
        direct = quiet(() -> compute_matrix(s, h.codomain; weights=wt))
        @test via.partition == direct.partition
        scale = maximum(abs.(matrix(direct)))
        @test scale > 0
        @test maximum(abs.(matrix(via) .- matrix(direct))) <= 1e-12 * scale
        @test population(via) ≈ population(direct) rtol=1e-12
        @test all(iszero, matrix(direct)[:, 3])   # the empty coarse group
    end
end

@testset "dropped contacts are excluded, not miscounted" begin
    partition = AgePartition([0, 18, 65])
    # participant 3's age and contact row 2's age both fall below the partition's
    # first limit, so assign_group returns nothing for each (src/types.jl:214-221).
    participants = DataFrame(part_id=[1, 2, 3], part_age=[10.0, 30.0, -5.0])
    contacts = DataFrame(part_id=[1, 1, 2, 3], cnt_age=[10.0, -1.0, 30.0, 30.0])
    survey = ContactSurvey(participants, contacts)

    cm = @test_logs(
        (:warn, r"dropped 2 contact\(s\): 1 with missing/unmapped contact group; 1 with missing/unmapped participant group"),
        compute_matrix(survey, partition))
    @test population(cm) == [1.0, 1.0, 0.0]
    @test matrix(cm) ≈ [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 0.0]
    # the two dropped rows add nothing to either counts or weights
    @test sum(matrix(cm) * Diagonal(population(cm))) ≈ 2.0

    # missing and non-finite contact ages both drop, by different branches of assign_group
    missing_survey = ContactSurvey(
        DataFrame(part_id=[1], part_age=[10.0]),
        DataFrame(part_id=[1, 1, 1, 1], cnt_age=[10.0, missing, NaN, Inf]),
    )
    cm_missing = @test_logs (:warn, r"dropped 3 contact\(s\): 3 with missing/unmapped contact group") compute_matrix(
        missing_survey, partition)
    @test matrix(cm_missing) ≈ [1.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]

    # an age above the last limit is NOT dropped: the top group is open-ended
    top_survey = ContactSurvey(
        DataFrame(part_id=[1], part_age=[10.0]),
        DataFrame(part_id=[1], cnt_age=[999.0]),
    )
    cm_top = @test_logs compute_matrix(top_survey, partition)   # asserts: no log records at all
    @test matrix(cm_top) ≈ [0.0 0.0 0.0; 0.0 0.0 0.0; 1.0 0.0 0.0]

    # The source-stratified construction mirrors both reachable drop reasons. Distinct
    # target/source partitions keep the roles observable: the target partition is
    # applied to contacts (rows), the source partition to participants (columns).
    coarse = AgePartition([0, 18])
    ssm = @test_logs(
        (:warn, r"^compute_source_stratified_matrix dropped 2 contact\(s\): 1 with missing/unmapped contact group; 1 with missing/unmapped participant group"),
        compute_source_stratified_matrix(survey, partition, coarse))
    @test size(matrix(ssm)) == (3, 2)
    @test population(ssm) == [1.0, 1.0]
    @test matrix(ssm) ≈ [1.0 0.0; 0.0 1.0; 0.0 0.0]
end

@testset "unknown participant id is dropped after in-place mutation" begin
    # ContactSurvey's constructor validates every contact's part_id against
    # participants, so this drop reason can't be triggered through the constructor,
    # filter_survey, or subset_survey — the only ways to build a survey. It exists to
    # protect compute_matrix/compute_source_stratified_matrix against a survey mutated
    # after construction: DataFrame fields are public and mutable, so external code
    # (e.g. a future package integration holding a ContactSurvey reference, such as
    # CategoricalInterventions.jl's planned ContACT extension) could append a contact
    # row directly to survey.contacts without going through validation. This test pins
    # that the drop-and-warn behaviour still holds if that ever happens.
    partition = AgePartition([0, 18, 65])
    survey = ContactSurvey(
        DataFrame(part_id=[1], part_age=[10.0]),
        DataFrame(part_id=[1], cnt_age=[10.0]),
    )
    push!(survey.contacts, (part_id=99, cnt_age=10.0))
    cm = @test_logs (:warn, r"^compute_matrix dropped 1 contact\(s\): 1 with unknown participant id") compute_matrix(survey, partition)
    @test matrix(cm) ≈ [1.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    @test population(cm) == [1.0, 0.0, 0.0]   # the phantom row adds no participant weight

    # the same branch exists in the source-stratified construction
    ssm = @test_logs(
        (:warn, r"^compute_source_stratified_matrix dropped 1 contact\(s\): 1 with unknown participant id"),
        compute_source_stratified_matrix(survey, partition, partition))
    @test matrix(ssm) ≈ [1.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
end

@testset "Coarsening" begin
    fine = AgePartition([0, 5, 18, 65])
    M = [4.0 1.0 0.5 0.2;
         1.0 3.0 1.0 0.3;
         0.5 1.0 2.5 0.8;
         0.2 0.3 0.8 1.5]
    pop = [500.0, 1000.0, 3000.0, 800.0]
    cm = ContactMatrix(M, fine, pop)

    # Coarsen to 2 groups
    coarse = AgePartition([0, 18])
    cm_coarse = coarsen(cm, coarse)
    @test n_groups(cm_coarse) == 2
    @test size(matrix(cm_coarse)) == (2, 2)

    # Population should be preserved
    @test sum(population(cm_coarse)) ≈ sum(pop)

    # Operator syntax
    cm_coarse2 = cm ↓ coarse
    @test matrix(cm_coarse2) ≈ matrix(cm_coarse)
end

@testset "Composition (⊕)" begin
    p = AgePartition([0, 18, 65])
    pop = [1000.0, 3000.0, 500.0]
    M_home = [2.0 0.5 0.3; 0.5 1.0 0.2; 0.3 0.2 1.5]
    M_work = [0.0 0.0 0.0; 0.0 2.0 0.5; 0.0 0.5 0.5]
    cm_home = ContactMatrix(M_home, p, pop)
    cm_work = ContactMatrix(M_work, p, pop)

    total = cm_home ⊕ cm_work
    @test matrix(total) ≈ M_home + M_work

    # Associativity
    M_school = [1.0 0.1 0.0; 0.1 0.5 0.0; 0.0 0.0 0.0]
    cm_school = ContactMatrix(M_school, p, pop)
    @test matrix((cm_home ⊕ cm_work) ⊕ cm_school) ≈ matrix(cm_home ⊕ (cm_work ⊕ cm_school))

    # Commutativity
    @test matrix(cm_home ⊕ cm_work) ≈ matrix(cm_work ⊕ cm_home)

    # Numeric types promote naturally
    cm_int = ContactMatrix([1 2 3; 4 5 6; 7 8 9], p, [1000, 3000, 500])
    mixed = cm_int ⊕ cm_home
    @test eltype(matrix(mixed)) == Float64
    @test matrix(mixed) ≈ [1 2 3; 4 5 6; 7 8 9] .+ M_home

    @testset "mismatched inputs are rejected" begin
        p2 = AgePartition([0, 10, 65])
        cm_diff_partition = ContactMatrix(M_home, p2, pop)
        @test_throws ArgumentError cm_home ⊕ cm_diff_partition

        cm_diff_pop = ContactMatrix(M_home, p, pop .+ 1.0)
        @test_throws ArgumentError cm_home ⊕ cm_diff_pop

        # Matching semantics is the third documented precondition; it is enforced by the
        # shared type parameter on compose_matrices, so the rejection is a MethodError.
        @test_throws MethodError cm_home ⊕ to_counts(cm_home)

        @test_throws ArgumentError compose_matrices(ContactMatrix[])
    end
end

@testset "Stratification (⊗)" begin
    p = AgePartition([0, 18, 65])
    pop = [1000.0, 3000.0, 500.0]
    M = [2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5]
    cm = ContactMatrix(M, p, pop)

    # Uniform mixing across 2 strata
    coupling = [0.7 0.3; 0.3 0.7]
    cm_strat = cm ⊗ coupling
    @test n_groups(cm_strat) == 6  # 2 strata × 3 ages
    @test cm_strat.partition isa ProductPartition
    @test group_labels(cm_strat)[1:3] == ["S1:[0,18)", "S1:[18,65)", "S1:65+"]

    # Block structure check: diagonal blocks should have coupling[i,i] * M
    M_strat = matrix(cm_strat)
    @test M_strat[1:3, 1:3] ≈ 0.7 .* M
    @test M_strat[4:6, 1:3] ≈ 0.3 .* M

    stratum_pop = [600.0 400.0;
                   2000.0 1000.0;
                   300.0 200.0]
    cm_strat_pop = stratify(cm, coupling;
        stratum_populations=stratum_pop,
        stratum_labels=["North", "South"],
    )
    @test population(cm_strat_pop) == vec(stratum_pop)
    @test group_labels(cm_strat_pop)[1:3] == ["North:[0,18)", "North:[18,65)", "North:65+"]

    @test_throws ArgumentError cm ⊗ [1.0 -0.1; 0.0 1.0]
    @test_throws ArgumentError stratify([cm, ContactMatrix(M, AgePartition([0, 10, 65]), pop)], coupling)
    @test_throws ArgumentError stratify([cm, ContactMatrix(M, p, pop, PerCapitaRate())], coupling)

    labelled = stratify([cm, cm], coupling; stratum_labels=["North", "South"])
    @test group_labels(labelled)[4:6] == ["South:[0,18)", "South:[18,65)", "South:65+"]
end

# Stratification.lean proves that ↔ commutes with ⊗ for a symmetric coupling, with every
# stratum's population equal to c·N for one constant c. These cases pin that domain.
@testset "symmetrisation commutes with stratification only when every stratum has population c·N" begin
    p = AgePartition([0, 18, 65])
    pop = [100.0, 1.0e6, 0.5]
    M = [2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5] .+ [0.0 0.4 0.0; 0.0 0.0 0.2; 0.3 0.0 0.0]
    cm = ContactMatrix(M, p, pop)
    D = [1.0 0.3; 0.3 2.0]
    sym_then_strat(; kw...) = matrix(stratify(↔(cm), D; kw...))
    strat_then_sym(; kw...) = matrix(↔(stratify(cm, D; kw...)))

    # The default split N/2 in each stratum, and any other single constant.
    @test strat_then_sym() ≈ sym_then_strat() rtol = 1e-12
    P_half = hcat(0.5 .* pop, 0.5 .* pop)
    @test strat_then_sym(stratum_populations=P_half) ≈
          sym_then_strat(stratum_populations=P_half) rtol = 1e-12

    # A different constant in each stratum: the cross-stratum blocks are symmetrised at
    # c₁·N_i and c₂·N_j, so the two orders differ.
    c = (0.4, 0.6)
    P_split = hcat(c[1] .* pop, c[2] .* pop)
    lhs = strat_then_sym(stratum_populations=P_split)
    rhs = sym_then_strat(stratum_populations=P_split)
    n = length(pop)
    for i in 1:n, j in 1:n
        # Row (stratum 1, group i), column (stratum 2, group j).
        expected = (D[1, 2] * M[i, j] * c[2] * pop[j] + D[2, 1] * M[j, i] * c[1] * pop[i]) /
                   (2 * c[2] * pop[j])
        @test lhs[i, n + j] ≈ expected rtol = 1e-12
    end
    @test !isapprox(lhs, rhs; rtol=1e-2)

    # An asymmetric coupling breaks the law even at the default split.
    D_asym = [1.0 0.3; 0.5 2.0]
    @test !isapprox(matrix(↔(stratify(cm, D_asym))), matrix(stratify(↔(cm), D_asym)); rtol=1e-2)
end

# stratify_coarsen regroups the sums of coarsen(stratify(...), f) without building the
# stratified matrix, so the two routes must agree to roundoff, carry the same population
# and labels, and accept and reject the same inputs.
@testset "blockwise ⊗ then ↓ equals coarsen of stratify" begin
    p = AgePartition([0, 18, 65])
    M1 = [2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5]
    M2 = [1.0 0.2 0.0; 0.4 2.0 0.6; 0.0 0.5 1.0]
    M3 = [0.5 0.5 0.5; 0.5 0.5 0.5; 0.5 0.5 0.5]
    Ns = [[1000.0, 3000.0, 500.0], [200.0, 800.0, 100.0], [50.0, 400.0, 900.0]]
    cms = [ContactMatrix(M, p, N) for (M, N) in zip((M1, M2, M3), Ns)]
    D = [0.8 0.1 0.0; 0.2 0.7 0.3; 0.0 0.2 0.7]       # not symmetric, with structural zeros
    sp = stratified_partition(p, 3)
    maps = (
        "sum over strata" => PartitionMap(sp, p),
        "onto strata" => PartitionMap(sp, sp.factors[1]),
        "non-contiguous" => PartitionMap(sp, AgePartition([0, 40]), [1, 2, 1, 2, 2, 1, 1, 1, 2]),
        "identity" => PartitionMap(sp, sp, collect(1:9)),
    )
    reps = (MeanContacts(), ContactCounts(), PerCapitaRate())
    agree(block, dense) = matrix(block) ≈ matrix(dense) && population(block) == population(dense) &&
        typeof(block.semantics) == typeof(dense.semantics) && group_labels(block) == group_labels(dense)

    @testset "heterogeneous strata: $name, $(nameof(typeof(s)))" for (name, f) in maps, s in reps
        cs = [reinterpret_units(c, s) for c in cms]
        dense = coarsen(stratify(cs, D), f)
        block = stratify_coarsen(cs, D, f)
        @test isapprox(matrix(block), matrix(dense); atol=1e-10)
        @test population(block) == population(dense)
        @test typeof(block.semantics) == typeof(dense.semantics)
        @test group_labels(block) == group_labels(dense)
    end

    @testset "shared local matrix: $(nameof(typeof(s)))" for s in reps
        c = reinterpret_units(cms[1], s)
        spop = reduce(hcat, Ns)
        for kw in ((;), (; stratum_populations=spop), (; stratum_populations=vec(spop))), (_, f) in maps
            dense = coarsen(stratify(c, D; kw...), f)
            block = stratify_coarsen(c, D, f; kw...)
            @test isapprox(matrix(block), matrix(dense); atol=1e-10)
            @test population(block) == population(dense)
            @test typeof(block.semantics) == typeof(dense.semantics)
        end
    end

    @testset "many strata with block-diagonal coupling" begin
        L = 200
        local_cms = [ContactMatrix(M1 .* (1 + r / L), p, Ns[1] .* (1 + (r % 7))) for r in 1:L]
        Dl = Matrix{Float64}(I, L, L)
        f = PartitionMap(stratified_partition(p, L), p)
        dense = coarsen(stratify(local_cms, Dl), f)
        block = stratify_coarsen(local_cms, Dl, f)
        @test isapprox(matrix(block), matrix(dense); atol=1e-10)
        @test population(block) == population(dense)

        # A Diagonal coupling takes the diagonal-only path and must give the same result.
        diag_block = stratify_coarsen(local_cms, Diagonal(ones(L)), f)
        @test isapprox(matrix(diag_block), matrix(block); atol=1e-10)
        @test population(diag_block) == population(block)
        @test_throws ArgumentError stratify_coarsen(local_cms, Diagonal(vcat(-1.0, ones(L - 1))), f)
    end

    # Inherited laws: since stratify_coarsen is ↓_f ∘ ⊗_D, it composes with further
    # coarsening (weightedCoarsen_functorial) and is additive at a fixed population
    # (stratify_distributes_over_add, with ↓ linear in the matrix).
    @testset "composes along g ∘ f" begin
        f = PartitionMap(sp, p)
        g = PartitionMap(p, AgePartition([0, 18]))
        for s in reps
            cs = [reinterpret_units(c, s) for c in cms]
            lhs = stratify_coarsen(cs, D, g ∘ f)
            rhs = coarsen(stratify_coarsen(cs, D, f), g)
            @test isapprox(matrix(lhs), matrix(rhs); atol=1e-10)
            @test population(lhs) ≈ population(rhs)
            @test typeof(lhs.semantics) == typeof(rhs.semantics)
        end
    end

    @testset "additive over ⊕ at a fixed population" begin
        f = PartitionMap(sp, AgePartition([0, 40]), [1, 2, 1, 2, 2, 1, 1, 1, 2])
        spop = reduce(hcat, Ns)
        a, b = ContactMatrix(M1, p, Ns[1]), ContactMatrix(M2, p, Ns[1])
        lhs = stratify_coarsen(a ⊕ b, D, f; stratum_populations=spop)
        rhs = stratify_coarsen(a, D, f; stratum_populations=spop) ⊕
              stratify_coarsen(b, D, f; stratum_populations=spop)
        @test isapprox(matrix(lhs), matrix(rhs); atol=1e-10)
        @test population(lhs) == population(rhs)
    end

    @testset "stratum labels carry through" begin
        labs = ["North", "Centre", "South"]
        spl = stratified_partition(p, 3; stratum_labels=labs)
        f = PartitionMap(spl, spl.factors[1])
        block = stratify_coarsen(cms, D, f; stratum_labels=labs)
        @test group_labels(block) == labs
        @test agree(block, coarsen(stratify(cms, D; stratum_labels=labs), f))
        # A map built on the default-labelled partition does not fit a relabelled one.
        @test_throws ArgumentError stratify_coarsen(cms, D, PartitionMap(sp, p); stratum_labels=labs)
    end

    @testset "same domain as the dense route at zero populations" begin
        outcome(g) = try g(); :accepted catch e; e isa ArgumentError ? :rejected : rethrow() end
        f = PartitionMap(sp, p)

        # Group 1 is empty in stratum 2 and carries no contacts there, so every input
        # converts; but it receives contacts from strata 1 and 3 (D[2,1], D[2,3] > 0), which
        # the dense route's PerCapitaRate conversion of the stratified matrix rejects.
        Nz = [Ns[1], [0.0, 800.0, 100.0], Ns[3]]
        Mz = [M1, [0.0 0.0 0.0; 0.0 2.0 0.6; 0.0 0.5 1.0], M3]
        for s in reps
            cs = [reinterpret_units(ContactMatrix(M, p, N), s) for (M, N) in zip(Mz, Nz)]
            @test outcome(() -> stratify_coarsen(cs, D, f)) == outcome(() -> coarsen(stratify(cs, D), f))
        end
        rate_inputs = [reinterpret_units(ContactMatrix(M, p, N), PerCapitaRate()) for (M, N) in zip(Mz, Nz)]
        @test outcome(() -> stratify_coarsen(rate_inputs, D, f)) == :rejected   # the case is not vacuous

        # Shared local matrix with a stratum population of zero for a group whose column
        # carries contacts: the ContactCounts conversion of the stratified matrix rejects it.
        spop = reduce(hcat, Ns)
        spop[1, 2] = 0.0
        for s in reps
            c = reinterpret_units(cms[1], s)
            @test outcome(() -> stratify_coarsen(c, D, f; stratum_populations=spop)) ==
                  outcome(() -> coarsen(stratify(c, D; stratum_populations=spop), f))
        end
        counts = reinterpret_units(cms[1], ContactCounts())
        @test outcome(() -> stratify_coarsen(counts, D, f; stratum_populations=spop)) == :rejected
    end

    @test_throws DimensionMismatch stratify_coarsen(cms, [1.0 0.0; 0.0 1.0], PartitionMap(sp, p))
    @test_throws ArgumentError stratify_coarsen(cms, D, PartitionMap(stratified_partition(p, 2), p))
    @test_throws ArgumentError stratify_coarsen(cms, [0.8 -0.1 0.0; 0.2 0.7 0.3; 0.0 0.2 0.7], PartitionMap(sp, p))
    @test_throws ArgumentError stratify_coarsen(cms[1], D, PartitionMap(sp, p);
                                                stratum_populations=-reduce(hcat, Ns))
end

@testset "Symmetrisation" begin
    p = AgePartition([0, 18, 65])
    pop = [1000.0, 3000.0, 500.0]
    M = [2.0 1.0 0.5; 1.5 3.0 1.0; 0.3 0.8 1.5]
    cm = ContactMatrix(M, p, pop)

    cm_sym = symmetrise(cm)
    M_sym = matrix(cm_sym)

    # Reciprocity: M_sym[i,j] * N_j = M_sym[j,i] * N_i
    for i in 1:3
        for j in 1:3
            @test M_sym[i, j] * pop[j] ≈ M_sym[j, i] * pop[i] atol=1e-10
        end
    end

    # Idempotence: symmetrise(symmetrise(M)) == symmetrise(M)
    cm_sym2 = symmetrise(cm_sym)
    @test matrix(cm_sym2) ≈ M_sym atol=1e-10
    @test matrix(↔(cm)) ≈ M_sym

    zero_pop_ok = ContactMatrix([0.0 0.0; 0.0 4.0], AgePartition([0, 18]), [0.0, 10.0])
    zero_pop_sym = symmetrise(zero_pop_ok)
    @test matrix(zero_pop_sym) == [0.0 0.0; 0.0 4.0]
    @test_throws ArgumentError symmetrise(
        ContactMatrix([1.0 2.0; 3.0 4.0], AgePartition([0, 18]), [0.0, 10.0])
    )
end

@testset "Demographic reprojection" begin
    p = AgePartition([0, 18])
    N = [100.0, 200.0]
    M = [0.0 1.0; 2.0 0.0]              # already reciprocal at N
    cm = ContactMatrix(M, p, N)

    Np = [50.0, 400.0]
    cm_proj = reproject(cm, Np)
    M_proj = matrix(cm_proj)

    # Hand-computed: M'[i,j] = (M[i,j]*N'[j] + M[j,i]*N'[i]) / (2*N'[j])
    @test M_proj ≈ [0.0 0.625; 5.0 0.0]
    @test population(cm_proj) == Np

    # Reciprocity: M'[i,j] * N'[j] == M'[j,i] * N'[i], for any input (reciprocal or not)
    M_nonrecip = [0.0 1.0; 3.0 0.0]     # not reciprocal at N
    cm_nonrecip = ContactMatrix(M_nonrecip, p, N)
    M_proj2 = matrix(reproject(cm_nonrecip, Np))
    for i in 1:2, j in 1:2
        @test M_proj2[i, j] * Np[j] ≈ M_proj2[j, i] * Np[i] atol=1e-10
    end

    # Identity: reprojecting a matrix already reciprocal at N onto N itself is a no-op
    @test matrix(reproject(cm, N)) ≈ M

    # Zero target population: zero contacts pass through, nonzero contacts throw
    zero_target_ok = reproject(ContactMatrix([0.0 0.0; 0.0 4.0], p, N), [0.0, 10.0])
    @test matrix(zero_target_ok) == [0.0 0.0; 0.0 4.0]
    @test_throws ArgumentError reproject(ContactMatrix([1.0 2.0; 3.0 4.0], p, N), [0.0, 10.0])

    # Target population length must match the partition
    @test_throws DimensionMismatch reproject(cm, [1.0, 2.0, 3.0])

    # Not functorial in the population: routing through an intermediate population
    # differs from reprojecting straight to the final one.
    Npp = [1.0, 1.0]
    two_step = matrix(reproject(reproject(cm, Np), Npp))
    one_step = matrix(reproject(cm, Npp))
    @test two_step ≉ one_step

    # Does not commute with coarsening: reproject-then-coarsen differs from
    # coarsen-then-reproject, even onto matching populations.
    fine = AgePartition([0, 10, 20, 30])
    coarse = AgePartition([0, 20])
    N4 = [100.0, 200.0, 150.0, 50.0]
    M4 = [0.0 1.0 0.5 0.2; 2.0 0.0 0.3 0.1; 0.4 0.6 0.0 0.8; 0.1 0.2 0.9 0.0]
    cm4 = ContactMatrix(M4, fine, N4)
    N4p = [80.0, 300.0, 60.0, 90.0]
    N_coarse_target = [N4p[1] + N4p[2], N4p[3] + N4p[4]]

    reproject_then_coarsen = coarsen(reproject(cm4, N4p), coarse)
    coarsen_then_reproject = reproject(coarsen(cm4, coarse), N_coarse_target)
    @test population(reproject_then_coarsen) ≈ population(coarsen_then_reproject)
    @test matrix(reproject_then_coarsen) ≉ matrix(coarsen_then_reproject)
end

@testset "Population transport" begin
    p = AgePartition([0, 18])
    N = [100.0, 200.0]
    M = [0.0 1.0; 2.0 0.0]              # reciprocal at N
    cm = ContactMatrix(M, p, N)
    Np = [50.0, 400.0]

    # Identity: transporting onto its own population is exact, unlike reproject
    @test matrix(transport_population(cm, N)) ≈ M
    @test population(transport_population(cm, N)) == N

    # The composition law holds algebraically (a diagonal-group action), unlike
    # reproject; numerically the two routes agree to floating-point roundoff, hence ≈
    Npp = [10.0, 20.0]
    two_step = matrix(transport_population(transport_population(cm, Np), Npp))
    one_step = matrix(transport_population(cm, Npp))
    @test two_step ≈ one_step

    # Total contacts preserved entrywise: M'[i,j]*N'[j] == M[i,j]*N[j]
    transported = matrix(transport_population(cm, Np))
    for i in 1:2, j in 1:2
        @test transported[i, j] * Np[j] ≈ M[i, j] * N[j]
    end

    # Reciprocity is preserved when the source is already reciprocal at its own
    # population (conditional, unlike reproject's unconditional repair)
    for i in 1:2, j in 1:2
        @test transported[i, j] * Np[j] ≈ transported[j, i] * Np[i] atol=1e-10
    end

    # Non-reciprocal input: transport carries the imbalance through unchanged in
    # total-contacts terms rather than repairing it (that's `reproject`'s job)
    M_nonrecip = [0.0 1.0; 3.0 0.0]      # not reciprocal at N
    cm_nonrecip = ContactMatrix(M_nonrecip, p, N)
    transported_nonrecip = matrix(transport_population(cm_nonrecip, Np))
    @test transported_nonrecip[1, 2] * Np[2] ≉ transported_nonrecip[2, 1] * Np[1]
    @test transported_nonrecip[1, 2] * Np[2] ≈ M_nonrecip[1, 2] * N[2]
    @test transported_nonrecip[2, 1] * Np[1] ≈ M_nonrecip[2, 1] * N[1]

    # Invertible for positive populations: the round trip recovers the original.
    # Reciprocity is irrelevant here — a non-reciprocal round trip is asserted below
    roundtrip = matrix(transport_population(transport_population(cm, Np), N))
    @test roundtrip ≈ M

    # Target population length must match the partition
    @test_throws DimensionMismatch transport_population(cm, [1.0, 2.0, 3.0])

    # Zero (or negative) target population is rejected outright: unlike
    # `reproject`, transport has no zero-population branch to fall back on
    @test_throws ArgumentError transport_population(cm, [0.0, 400.0])
    @test_throws ArgumentError transport_population(cm, [-1.0, 400.0])

    # Identity is bitwise exact, so these assert `==` rather than `≈`. A column
    # whose population is unchanged is copied rather than rescaled, because
    # `0.1*3.0/3.0` is `0.10000000000000002`.
    p_exact = AgePartition([0, 18])
    cm_exact = ContactMatrix([0.1 1.0; 0.7 2.0], p_exact, [3.0, 5.0])
    identity_transport = transport_population(cm_exact, [3.0, 5.0])
    @test matrix(identity_transport) == matrix(cm_exact)
    @test population(identity_transport) == population(cm_exact)

    # The copy is per column, so a partial demographic update leaves the groups
    # whose population did not change bitwise unchanged.
    partial = transport_population(cm_exact, [3.0, 10.0])
    @test matrix(partial)[:, 1] == matrix(cm_exact)[:, 1]
    @test matrix(partial)[:, 2] ≈ [0.5, 1.0]

    # An empty source group is admitted when it carries no contacts: there is
    # nothing to carry forward, and the transported column stays zero.
    empty_ok = ContactMatrix([0.0 1.0; 0.0 2.0], p_exact, [0.0, 10.0])
    transported_empty = transport_population(empty_ok, [5.0, 20.0])
    @test matrix(transported_empty)[:, 1] == [0.0, 0.0]
    @test matrix(transported_empty)[:, 2] ≈ [0.5, 1.0]

    # An empty source group whose participant column is nonzero is rejected: those
    # contacts would be silently discarded.
    empty_bad = [5.0 7.0; 2.0 1.0]
    for semantics in (MeanContacts(), ContactCounts())
        @test_throws ArgumentError transport_population(
            ContactMatrix(empty_bad, p_exact, [0.0, 10.0], semantics), [5.0, 10.0])
    end

    # A zero row with a nonzero column is rejected in every representation: the
    # column is what transport guards.
    zero_row_nonzero_col = [0.0 0.0; 2.0 0.0]
    for semantics in (MeanContacts(), ContactCounts(), PerCapitaRate())
        @test_throws ArgumentError transport_population(
            ContactMatrix(zero_row_nonzero_col, p_exact, [0.0, 10.0], semantics),
            [5.0, 10.0])
    end

    # The mirror case pins the asymmetry. Transport guards the column, while
    # `reinterpret_units` guards whichever axis it rescales, and converting to
    # `PerCapitaRate` rescales rows. So an empty group with a zero column but a
    # nonzero row is accepted under the two representations that reach
    # `_transport_at` unconverted, and rejected under the one that must convert.
    # Whether a matrix is accepted at a zero population is therefore
    # representation-dependent, and that is a property of the guards, not a bug.
    zero_col_nonzero_row = [0.0 5.0; 0.0 3.0]
    accepted = transport_population(
        ContactMatrix(zero_col_nonzero_row, p_exact, [0.0, 10.0]), [5.0, 20.0])
    @test matrix(accepted) ≈ [0.0 2.5; 0.0 1.5] atol=1e-10
    # In `ContactCounts` the same transport leaves the matrix alone, since total
    # contacts are what it holds fixed; only the attached population changes.
    counts_out = transport_population(
        ContactMatrix(zero_col_nonzero_row, p_exact, [0.0, 10.0], ContactCounts()),
        [5.0, 20.0])
    @test matrix(counts_out) ≈ zero_col_nonzero_row atol=1e-10
    @test population(counts_out) == [5.0, 20.0]
    @test_throws ArgumentError transport_population(
        ContactMatrix(zero_col_nonzero_row, p_exact, [0.0, 10.0], PerCapitaRate()),
        [5.0, 20.0])

    # The identity returns a fresh matrix, not `cm` itself: `ContactMatrix` wraps
    # mutable arrays, so aliasing would let a caller's edit reach back into the
    # input. Bitwise exactness is unaffected, since the constructor copies.
    aliased = transport_population(cm_exact, population(cm_exact))
    @test aliased !== cm_exact
    @test matrix(aliased) !== matrix(cm_exact)

    # Composition survives an admissible zero source. Only the intermediate and
    # final populations must be positive — `populationTransport_comp` assumes
    # nothing about the initial one — so a one-way transport out of an empty group
    # still composes with what follows.
    zero_src = ContactMatrix([0.0 1.0; 0.0 2.0], p_exact, [0.0, 10.0])
    @test matrix(transport_population(
              transport_population(zero_src, [5.0, 20.0]), [8.0, 30.0])) ≈
          matrix(transport_population(zero_src, [8.0, 30.0])) atol=1e-10

    # Invertibility does not depend on reciprocity, so round-trip a matrix that is
    # not reciprocal at its own population.
    not_recip = ContactMatrix([0.0 1.0; 3.0 0.0], p_exact, [100.0, 200.0])
    @test matrix(transport_population(
              transport_population(not_recip, [50.0, 400.0]), [100.0, 200.0])) ≈
          matrix(not_recip) atol=1e-10
end

@testset "transport: coarsening equivariance" begin
    fine = AgePartition([0, 10, 20, 30])
    coarse = AgePartition([0, 18])
    N4 = [100.0, 200.0, 150.0, 50.0]
    N4p = [80.0, 300.0, 60.0, 90.0]
    M4 = [0.0 1.0 0.5 0.2; 2.0 0.0 0.3 0.1; 0.4 0.6 0.0 0.8; 0.1 0.2 0.9 0.0]
    cm4 = ContactMatrix(M4, fine, N4)

    # Coarsening adds up the contacts of the groups it merges, and transport
    # leaves those totals alone, so doing the two in either order gives the same
    # matrix — provided the coarse target population is the fine one added up the
    # same way. This holds however the fine groups are assigned to coarse ones,
    # which is why the loop also covers assignments that interleave them rather
    # than only ones that keep them adjacent. Reprojection has no matching law;
    # the "Demographic reprojection" testset pins that failure.
    for assignment in ([1, 1, 2, 2], [1, 2, 1, 2], [2, 1, 2, 1])
        f = PartitionMap(fine, coarse, assignment)
        coarse_target = zeros(2)
        for j in 1:4
            coarse_target[assignment[j]] += N4p[j]
        end

        transport_then_coarsen = coarsen(transport_population(cm4, N4p), f)
        coarsen_then_transport = transport_population(coarsen(cm4, f), coarse_target)
        @test population(transport_then_coarsen) ≈ population(coarsen_then_transport)
        @test matrix(transport_then_coarsen) ≈ matrix(coarsen_then_transport) atol=1e-10
        @test transport_then_coarsen.semantics isa MeanContacts
    end

    # A coarse group whose whole source fibre is empty. This is the case
    # `weightedCoarsen_populationTransport_nonneg` was added for: the general
    # theorem's `hNJ` excludes it, and nonnegativity is what discharges the
    # hypothesis, since a fibre summing to zero forces every member to zero.
    # Groups 1 and 2 are empty, so they report no contacts as participants and
    # their columns are zero — a matrix with contacts there would (rightly) be
    # rejected by the zero-source guard instead.
    M4_empty = [0.0 0.0 0.5 0.2; 0.0 0.0 0.3 0.1; 0.0 0.0 0.0 0.8; 0.0 0.0 0.9 0.0]
    cm4_empty = ContactMatrix(M4_empty, fine, [0.0, 0.0, 150.0, 50.0])
    f_empty = PartitionMap(fine, coarse, [1, 1, 2, 2])
    coarse_target = [N4p[1] + N4p[2], N4p[3] + N4p[4]]
    @test population(coarsen(cm4_empty, f_empty)) ≈ [0.0, 200.0]
    empty_lhs = coarsen(transport_population(cm4_empty, N4p), f_empty)
    empty_rhs = transport_population(coarsen(cm4_empty, f_empty), coarse_target)
    @test matrix(empty_lhs) ≈ matrix(empty_rhs) atol=1e-10
    @test !any(isnan, matrix(empty_lhs))
end

@testset "transport: symmetrisation commutativity" begin
    p = AgePartition([0, 18])
    N = [100.0, 200.0]
    Np = [50.0, 400.0]
    cm = ContactMatrix([0.0 1.0; 3.0 0.0], p, N)     # not reciprocal at N

    # Symmetrisation replaces total contacts by their symmetric part, transport
    # leaves total contacts alone, so the order does not matter. Stronger than
    # transport's conditional reciprocity preservation, which says nothing about
    # input that is not already reciprocal.
    @test matrix(transport_population(symmetrise(cm), Np)) ≈
          matrix(symmetrise(transport_population(cm, Np))) atol=1e-10
end

@testset "coarsening commutes with symmetrisation (↓ ∘ ↔ = ↔ ∘ ↓)" begin
    fine = AgePartition([0, 10, 20, 30])
    coarse2 = AgePartition([0, 18])
    coarse3 = AgePartition([0, 18, 65])
    M4 = [0.0 1.0 0.5 0.2; 2.0 0.0 0.3 0.1; 0.4 0.6 0.0 0.8; 0.1 0.2 0.9 0.0]
    cm4 = ContactMatrix(M4, fine, [100.0, 200.0, 150.0, 50.0])   # not reciprocal

    # Group 1 is empty. `symmetrise` accepts this because no populated participant group
    # reports contacts with it (its row is zero off its own column); its column may be
    # nonzero. This is the `hcons` of `weightedCoarsen_symmetriseSafe` (ContactCat.lean).
    M4_empty = [0.7 0.0 0.0 0.0; 2.0 0.0 0.3 0.1; 0.4 0.6 0.0 0.8; 0.1 0.2 0.9 0.0]
    cm4_empty = ContactMatrix(M4_empty, fine, [0.0, 200.0, 150.0, 50.0])

    # Adjacent, interleaved, and non-surjective (coarse group 2 is hit by nothing, so it
    # has zero population), as the theorem assumes nothing about the map.
    maps = (PartitionMap(fine, coarse2, [1, 1, 2, 2]),
            PartitionMap(fine, coarse2, [1, 2, 1, 2]),
            PartitionMap(fine, coarse3, [1, 1, 3, 3]),
            PartitionMap(fine, coarse3, [3, 1, 3, 1]))

    for cm in (cm4, cm4_empty), f in maps
        sym_then_coarsen = coarsen(symmetrise(cm), f)
        coarsen_then_sym = symmetrise(coarsen(cm, f))
        @test matrix(sym_then_coarsen) ≈ matrix(coarsen_then_sym) atol=1e-12
        @test population(sym_then_coarsen) == population(coarsen_then_sym)
        @test sym_then_coarsen.semantics isa MeanContacts
    end

    # The Lean theorem is stated in MeanContacts; the other representations follow by
    # transport, which this checks on positive populations, where conversion is defined.
    for s in (ContactCounts(), PerCapitaRate()), f in maps[1:2]
        cm = reinterpret_units(cm4, s)
        sym_then_coarsen = coarsen(symmetrise(cm), f)
        coarsen_then_sym = symmetrise(coarsen(cm, f))
        @test matrix(sym_then_coarsen) ≈ matrix(coarsen_then_sym) atol=1e-10
        @test sym_then_coarsen.semantics isa typeof(s)
    end

    # Symmetrising after coarsening accepts strictly more inputs
    # (`weightedCoarsen_hcons_strict`): here the empty group 1 reports contacts with the
    # populated group 2, so `symmetrise` rejects the fine matrix, while merging the two
    # leaves one populated group that it accepts.
    two = AgePartition([0, 18])
    one = AgePartition([0])
    witness = ContactMatrix([0.0 1.0; 0.0 0.0], two, [0.0, 1.0])
    merge = PartitionMap(two, one, [1, 1])
    @test_throws ArgumentError symmetrise(witness)
    @test matrix(symmetrise(coarsen(witness, merge))) == fill(1.0, 1, 1)
end

@testset "coarsening along the identity is the normal-form projection" begin
    p = AgePartition([0, 18])
    id_map = PartitionMap(p, p, [1, 2])

    # Exact, not approximate: each weight is N_j / N_j, which is exactly 1.0 in floating
    # point, so a matrix with no empty groups comes back bit for bit.
    M = [2.0 0.5; 1.0 1.5]
    @test matrix(coarsen(ContactMatrix(M, p, [100.0, 200.0]), id_map)) == M

    # An empty participant group's column carries no total contacts, so coarsening returns
    # it as zero (`weightedCoarsen_id`), even along the identity.
    with_empty = ContactMatrix([0.5 0.0; 8.0 0.4], p, [0.0, 100.0])
    @test matrix(coarsen(with_empty, id_map)) == [0.0 0.0; 0.0 0.4]
end

@testset "transport and reprojection: additivity over ⊕" begin
    p = AgePartition([0, 18])
    N = [100.0, 200.0]
    Np = [50.0, 400.0]
    home = ContactMatrix([0.0 1.0; 2.0 0.0], p, N)
    work = ContactMatrix([1.0 0.5; 0.25 2.0], p, N)

    # Both are linear in the matrix at a fixed target population, so settings can
    # be composed before or after either one. `⊕` requires its arguments to share
    # a population, which is why both parts are built at `N`; reprojection itself
    # never reads the source population.
    @test matrix(transport_population(home ⊕ work, Np)) ≈
          matrix(transport_population(home, Np) ⊕ transport_population(work, Np)) atol=1e-10
    @test matrix(reproject(home ⊕ work, Np)) ≈
          matrix(reproject(home, Np) ⊕ reproject(work, Np)) atol=1e-10
end

@testset "reprojection: idempotence at a fixed target" begin
    p = AgePartition([0, 18])
    N = [100.0, 200.0]
    Np = [50.0, 400.0]
    cm = ContactMatrix([0.0 1.0; 3.0 0.0], p, N)     # not reciprocal at N

    # Reprojection always returns a matrix reciprocal at the target population,
    # and is the identity on such matrices, so repeating it at the same target
    # changes nothing. This is the case of the composition law where both targets
    # coincide; the general case fails, as the "Demographic reprojection" testset
    # asserts.
    once = reproject(cm, Np)
    twice = reproject(once, Np)
    @test matrix(twice) ≈ matrix(once) atol=1e-10
    @test population(twice) == Np
    @test twice.semantics isa MeanContacts
end

# ---------------------------------------------------------------------------
# POLYMOD UK: cross-validation against socialmixr's reprojection formula
# ---------------------------------------------------------------------------
# Uses a pre-computed R reference matrix committed as a CSV fixture
# (test/fixtures/reprojection/). build_raw_matrix.jl builds the raw matrix
# below from the bundled POLYMOD UK data; compute_reference.R applies
# socialmixr's own normalise_weighted_matrix formula to it and writes
# reprojection_polymod_matrix_R.csv. This validates that ContACT.jl's
# `reproject` produces identical results to socialmixr's own formula.
#
# Data is bundled locally (data/polymod_uk_*.csv); no download is needed.
@testset "reproject matches socialmixr's normalise_weighted_matrix (POLYMOD UK)" begin
    data_dir = joinpath(@__DIR__, "..", "data")
    fixture_dir = joinpath(@__DIR__, "fixtures", "reprojection")

    parse_age(x::AbstractString) = x == "NA" ? missing : parse(Float64, x)
    parse_age(x::Real) = Float64(x)
    parse_age(::Missing) = missing

    participants = CSV.read(joinpath(data_dir, "polymod_uk_participants.csv"), DataFrame)
    contacts = CSV.read(joinpath(data_dir, "polymod_uk_contacts.csv"), DataFrame)
    rename!(participants, :part_age_exact => :part_age)
    participants.part_age = Float64.(participants.part_age)
    cnt_exact = parse_age.(contacts.cnt_age_exact)
    cnt_min = parse_age.(contacts.cnt_age_est_min)
    cnt_max = parse_age.(contacts.cnt_age_est_max)
    contacts.cnt_age = coalesce.(cnt_exact, (cnt_min .+ cnt_max) ./ 2)
    select!(contacts, [:part_id, :cnt_age])
    dropmissing!(contacts, :cnt_age)
    valid_ids = Set(participants.part_id)
    filter!(row -> row.part_id in valid_ids, contacts)

    survey = ContactSurvey(participants, contacts)
    age_partition = AgePartition([0, 18, 65])
    uk_pop_age = [11000.0, 33000.0, 9500.0]
    cm_age = compute_matrix(survey, age_partition; population=uk_pop_age)

    target_pop = [10500.0, 34000.0, 13500.0]
    proj = reproject(cm_age, target_pop)

    ref_df = CSV.read(joinpath(fixture_dir, "reprojection_polymod_matrix_R.csv"), DataFrame)
    ref = Matrix{Float64}(ref_df[:, 2:end])

    @test isapprox(matrix(proj), ref; atol=1e-4)
end

@testset "Refinement" begin
    # Start with a coarse matrix, refine it
    coarse = AgePartition([0, 18, 65])
    M = [2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5]
    pop_coarse = [2000.0, 4000.0, 1000.0]
    cm = ContactMatrix(M, coarse, pop_coarse)

    fine = AgePartition([0, 5, 18, 45, 65])
    fine_pop = [800.0, 1200.0, 2000.0, 2000.0, 1000.0]
    f = PartitionMap(fine, coarse)
    cm_fine = refine(cm, fine, fine_pop)

    @test n_groups(cm_fine) == 5
    @test population(cm_fine) == fine_pop

    # M_fine[i, j] = M_coarse[I, J] * N_i / N_I. The fibres are {1,2}, {3,4}, {5},
    # so the contactee shares are 0.4, 0.6, 0.5, 0.5, 1.0 and the columns within a
    # coarse group are equal.
    @test matrix(cm_fine) ≈ [0.8 0.8 0.4 0.4 0.2
                             1.2 1.2 0.6 0.6 0.3
                             0.5 0.5 1.5 1.5 0.5
                             0.5 0.5 1.5 1.5 0.5
                             0.5 0.5 1.0 1.0 1.5]

    @testset "coarsening recovers the coarse matrix" begin
        @test matrix(coarsen(cm_fine, f)) ≈ M
        @test population(coarsen(cm_fine, f)) ≈ pop_coarse
    end

    counts(c) = matrix(c) * Diagonal(population(c))

    @testset "total contacts preserved" begin
        @test sum(counts(cm_fine)) ≈ sum(counts(cm))
    end

    @testset "the prior determines the refined matrix" begin
        other_pop = [200.0, 1800.0, 3000.0, 1000.0, 1000.0]
        other = refine(cm, fine, other_pop)
        @test !(matrix(other) ≈ matrix(cm_fine))
        @test matrix(coarsen(other, f)) ≈ M
    end

    @testset "reciprocity preserved" begin
        C = counts(refine(↔(cm), fine, fine_pop))
        @test C ≈ transpose(C)
        # The unsymmetrised fixture is not reciprocal, so this is a real hypothesis
        C_raw = counts(cm)
        @test !(C_raw ≈ transpose(C_raw))
    end

    @testset "not a two-sided inverse" begin
        M_fine = [1.0 2.0 0.5 0.5 0.1
                  3.0 1.0 0.5 0.5 0.1
                  0.5 0.5 2.0 1.0 0.2
                  0.5 0.5 1.0 2.0 0.2
                  0.1 0.1 0.2 0.2 1.0]
        start = ContactMatrix(M_fine, fine, fine_pop)
        round_trip = refine(coarsen(start, f), fine, fine_pop)
        @test !(matrix(round_trip) ≈ M_fine)
        # Coarsening is still recovered, so the failure is loss of within-group
        # structure rather than a broken section.
        @test matrix(coarsen(round_trip, f)) ≈ matrix(coarsen(start, f))
    end

    @testset "empty fine group is empty on both axes" begin
        empty_pop = [0.0, 2000.0, 2000.0, 2000.0, 1000.0]
        ef = refine(cm, fine, empty_pop)
        @test all(iszero, matrix(ef)[1, :])
        @test all(iszero, matrix(ef)[:, 1])
        @test matrix(coarsen(ef, f)) ≈ M
        # Zero on both axes is what lets every representation accept the result;
        # a nonzero column at zero population is rejected by reinterpret_units.
        for s in (MeanContacts(), ContactCounts(), PerCapitaRate())
            @test matrix(refine(reinterpret_units(cm, s), fine, empty_pop)) ≈
                  matrix(reinterpret_units(ef, s))
        end
    end

    @testset "empty coarse group must carry no contacts" begin
        empty_coarse = [2000.0, 0.0, 1000.0]
        split = [800.0, 1200.0, 0.0, 0.0, 1000.0]

        # Nonzero row: no population shares to split those contacts by
        @test_throws ArgumentError refine(
            ContactMatrix(M, coarse, empty_coarse), fine, split)

        # Nonzero column: the fine subgroups are empty, so they cannot carry it
        zero_row = copy(M)
        zero_row[2, :] .= 0.0
        @test_throws ArgumentError refine(
            ContactMatrix(zero_row, coarse, empty_coarse), fine, split)

        zero_both = copy(zero_row)
        zero_both[:, 2] .= 0.0
        ok = refine(ContactMatrix(zero_both, coarse, empty_coarse), fine, split)
        @test all(isfinite, matrix(ok))
        @test matrix(coarsen(ok, f)) ≈ zero_both
    end

    @testset "an empty coarse group must be empty in the prior too" begin
        # The aggregation check is approximate and scales with the largest
        # population, so at this scale it accepts a prior that puts five people
        # into the empty group — which would bypass the guard above.
        two = AgePartition([0, 18])
        four = AgePartition([0, 5, 18, 45])
        empty_col = ContactMatrix([0.0 0.0; 1.0 1.0], two, [0.0, 1.0e9])
        @test isapprox([5.0, 1.0e9], [0.0, 1.0e9]; rtol=1e-8, atol=1e-8)

        err = try
            refine(empty_col, four, [2.5, 2.5, 5.0e8, 5.0e8])
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("exactly zero", sprint(showerror, err))

        # Stated exactly, the same input is rejected by the zero-column guard
        @test_throws ArgumentError refine(empty_col, four, [0.0, 0.0, 5.0e8, 5.0e8])

        # The mismatch is rejected in the other direction too
        nearly_empty = ContactMatrix([0.0 0.0; 0.0 1.0], two, [1.0e-9, 1.0e9])
        @test_throws ArgumentError refine(nearly_empty, four, [0.0, 0.0, 5.0e8, 5.0e8])
    end
end

@testset "Activity refinement" begin
    participants = DataFrame(
        part_id = 1:4,
        part_age = [10.0, 10.0, 30.0, 30.0],
        part_sex = ["F", "F", "M", "M"],
        score = [1.0, 3.0, 1.0, 3.0],
    )
    contacts = DataFrame(
        part_id = [1, 1, 2, 2, 2, 2, 3, 3, 4, 4, 4, 4],
        cnt_age = [10.0, 30.0, 10.0, 10.0, 30.0, 30.0,
                   10.0, 30.0, 10.0, 10.0, 30.0, 30.0],
        cnt_sex = ["F", "M", "F", "F", "M", "M",
                   "F", "M", "F", "F", "M", "M"],
    )
    survey = ContactSurvey(participants, contacts)
    base = AgePartition([0, 18])
    cm = survey ▷ base
    @test matrix(cm) ≈ [1.5 1.5; 1.5 1.5]

    spec = ActivityRefinement(survey; n=2, mixing=:assortative, score_col=:score)
    refined = activity_refine(cm, spec)
    @test refined.partition isa ProductPartition
    @test group_labels(refined) == ["[0,18):low", "[0,18):high", "18+:low", "18+:high"]
    @test population(refined) == [1.0, 1.0, 1.0, 1.0]
    @test matrix(refined ↓ base) ≈ matrix(cm)
    @test matrix(cm ↑ spec) ≈ matrix(refined)
    @test matrix(cm ⤊ spec) ≈ matrix(refined)

    C = matrix(refined) * Diagonal(population(refined))
    @test C ≈ transpose(C)

    for mixing in (:disassortative, :proportionate)
        refined_mixing = activity_refine(survey, cm; n=2, mixing=mixing, score_col=:score)
        @test matrix(refined_mixing ↓ base) ≈ matrix(cm)
        C_mixing = matrix(refined_mixing) * Diagonal(population(refined_mixing))
        @test C_mixing ≈ transpose(C_mixing)
    end

    sex = CategoricalPartition(:sex;
        participant_col=:part_sex,
        contact_col=:cnt_sex,
        levels=["F", "M"],
    )
    sex_activity = activity_partition(survey, sex; cutpoints=[2.0], score_col=:score)
    @test sex_activity isa ProductPartition
    @test group_labels(sex_activity) == ["F:low", "F:high", "M:low", "M:high"]
    refined_sex = activity_refine(survey, survey ▷ sex;
        cutpoints=[2.0],
        mixing=:proportionate,
        score_col=:score,
    )
    @test matrix(refined_sex ↓ sex) ≈ matrix(survey ▷ sex)

    row = [1.0, 3.6]
    col = [1.2, 3.4]
    @test activity_mixing_plan(row, col, :assortative) ≈ [1.0 0.0; 0.2 3.4]
    @test activity_mixing_plan(row, col, :disassortative) ≈ [0.0 1.0; 1.2 2.4]
    @test activity_mixing_plan(row, col, :proportionate) ≈ row * transpose(col) ./ sum(row)

    @testset "activity_mixing_plan rejects invalid marginals" begin
        @test_throws DimensionMismatch activity_mixing_plan([1.0, 2.0], [1.0, 1.0, 1.0])
        @test_throws ArgumentError activity_mixing_plan([-1.0, 2.0], [1.0, 0.0])  # row branch
        @test_throws ArgumentError activity_mixing_plan([1.0, 0.0], [-1.0, 2.0])  # column branch
        @test_throws ArgumentError activity_mixing_plan([NaN, 1.0], [1.0, 0.0])   # non-finite
        @test_throws ArgumentError activity_mixing_plan([1.0, 2.0], [1.0, 1.0])   # totals 3 vs 2
    end

    @test_throws ArgumentError activity_refine(
        ContactMatrix([1.0 2.0; 0.0 1.0], base, [2.0, 2.0]),
        spec,
    )
end

@testset "Generalized contact matrices" begin
    age = AgePartition([0, 18])
    pop = [100.0, 200.0]
    base = ContactMatrix([2.0 0.5; 1.0 1.5], age, pop)
    ses = CategoricalPartition(:ses;
        levels=["low", "middle", "high"],
        labels=["low", "middle", "high"],
    )
    dist = [0.35, 0.45, 0.20]

    random_spec = GeneralizedLift(ses; distribution=dist, mixing=:random)
    g_random = base ⊠ random_spec
    @test g_random.partition isa ProductPartition
    @test group_labels(g_random) == [
        "[0,18):low", "[0,18):middle", "[0,18):high",
        "18+:low", "18+:middle", "18+:high",
    ]
    @test population(g_random) ≈ product_population(pop, dist)
    @test matrix(g_random ↓ age) ≈ matrix(base)
    @test matrix(base ↑ random_spec) ≈ matrix(g_random)
    @test matrix(generalize(base, ses; distribution=dist)) ≈ matrix(g_random)
    @test ρ(g_random) ≈ ρ(base)

    activity = [0.2, 0.4, 0.4]
    assortativity = [0.60, 0.50, 0.65]
    split = [0.60, 0.60, 0.50]
    assortative_spec = GeneralizedLift(ses;
        distribution=dist,
        mixing=AssortativeDimensionMixing(activity, assortativity; offdiag_split=split),
    )
    g_assortative = base ⊠ assortative_spec
    @test matrix(g_assortative ↓ age) ≈ matrix(base)
    total_assortative = matrix(g_assortative) * Diagonal(population(g_assortative))
    @test total_assortative ≈ transpose(total_assortative)
    @test !(ρ(g_assortative) ≈ ρ(base))

    explicit_block = BlockMixing(dist * transpose(dist))
    pop_matrix = [35.0 45.0 20.0;
                  70.0 90.0 40.0]
    g_joint = generalize(base, ses, pop_matrix; mixing=explicit_block)
    @test population(g_joint) ≈ [35.0, 45.0, 20.0, 70.0, 90.0, 40.0]
    @test matrix(g_joint ↓ age) ≈ matrix(base)
    @test n_groups(g_joint ↓ ses) == 3

    K = next_generation_matrix(base; transmissibility=0.5, recovery_rate=0.25)
    @test K ≈ 2.0 .* matrix(base)
    @test R₀(base; transmissibility=0.5, recovery_rate=0.25) ≈ 2.0 * ρ(base)
    beta = calibrate_transmissibility(base, 2.7; recovery_rate=0.25)
    @test R0(base; transmissibility=beta, recovery_rate=0.25) ≈ 2.7

    @test_throws ArgumentError GeneralizedLift(ses; distribution=[0.5, 0.5, 0.5])
    @test_throws ArgumentError generalize(base, ses, [10.0, 20.0, 30.0, 40.0, 50.0, 60.0])
    @test_throws ArgumentError BlockMixing([0.5 0.5; 0.5 0.5])

    @testset "assortative mixing kernel guards" begin
        ses2 = CategoricalPartition(:ses2; levels=["low", "high"])
        ses3 = CategoricalPartition(:ses3; levels=["low", "middle", "high"])
        ses4 = CategoricalPartition(:ses4; levels=["a", "b", "c", "d"])

        # The constructor itself only checks the simplex and [0,1] ranges ...
        unequal = AssortativeDimensionMixing([0.5, 0.5], [0.9, 0.1])
        @test unequal isa AssortativeDimensionMixing
        # ... the feasibility condition (1-r₁)·a₁ == (1-r₂)·a₂ is enforced during the lift.
        @test_throws ArgumentError generalize(base, ses2; distribution=[0.5, 0.5], mixing=unequal)

        # Balanced cross-group mass is accepted, and the lift still coarsens back.
        balanced = AssortativeDimensionMixing([0.5, 0.5], [0.6, 0.6])
        g2 = generalize(base, ses2; distribution=[0.5, 0.5], mixing=balanced)
        @test matrix(g2 ↓ age) ≈ matrix(base)

        # Four groups: automatic assortative diagonal blocks are not implemented.
        @test_throws ArgumentError generalize(base, ses4;
            distribution=fill(0.25, 4),
            mixing=AssortativeDimensionMixing(fill(0.25, 4), fill(0.5, 4)))

        # offdiag_split is the three-group Manna construction only. Reaching this guard needs
        # a diagonal block that *does* build (n=2, balanced), so the failure is the split itself.
        @test_throws ArgumentError generalize(base, ses2;
            distribution=[0.5, 0.5],
            mixing=AssortativeDimensionMixing([0.5, 0.5], [0.6, 0.6]; offdiag_split=[0.5, 0.5]))

        # activity length must match the added partition (src/generalized_lift.jl:339-340)
        @test_throws DimensionMismatch generalize(base, ses3;
            distribution=[0.3, 0.3, 0.4],
            mixing=AssortativeDimensionMixing([0.5, 0.5], [0.6, 0.6]))

        # n=3 parameters implying negative off-diagonal mass (src/generalized_lift.jl:407-410)
        @test_throws ArgumentError generalize(base, ses3;
            distribution=[0.3, 0.3, 0.4],
            mixing=AssortativeDimensionMixing([0.1, 0.1, 0.8], [0.0, 0.0, 0.0]))
    end
end

@testset "⊠ coarsens back to the base matrix and population on every accepted input" begin
    age = AgePartition([0, 15])
    ses = CategoricalPartition(:ses; levels=["low", "high"])
    recovered(g) = coarsen(g, PartitionMap(g.partition, age))
    counts(cm) = matrix(cm) * Diagonal(population(cm))
    # Compared entry by entry: a whole-array `≈` scales its tolerance by the largest
    # entry, which is the failure these tests exist to catch.
    entrywise(a, b) = all(isapprox.(a, b; rtol=1e-12))

    # A small group beside a large one.
    N = [10.0, 1e9]
    C = [2.0 3.0; 3.0 4e9]
    base = ContactMatrix(C ./ transpose(N), age, N)

    @testset "product population is checked group by group" begin
        # Sums to [15, 1e9]: within 1e-8 of N as a vector, but 50% off in group 1.
        @test_throws ArgumentError generalize(base, ses, [7.5 7.5; 5e8 5e8])
        # Within 1e-8 in every group: accepted, and rescaled so coarsening recovers N.
        g = generalize(base, ses, [5.0 (5.0 + 1e-8); 5e8 5e8])
        @test entrywise(population(recovered(g)), N)
        @test entrywise(matrix(recovered(g)), matrix(base))
        # A product population that already sums exactly is kept bit for bit.
        @test population(generalize(base, ses, [4.0 6.0; 4e8 6e8])) == [4.0, 6.0, 4e8, 6e8]
    end

    @testset "empty groups agree exactly" begin
        N0 = [0.0, 1e9]
        empty = ContactMatrix([0.0 0.0; 0.0 4.0], age, N0)
        # Five people in the empty group: within 1e-8 of N0 as a vector.
        @test_throws ArgumentError generalize(empty, ses, [2.5 2.5; 5e8 5e8])
        # A populated group whose product population sums to zero.
        small = ContactMatrix(C ./ transpose([5.0, 1e9]), age, [5.0, 1e9])
        @test_throws ArgumentError generalize(small, ses, [0.0 0.0; 5e8 5e8])
        # An empty group's participant column carries no total contacts, so the lift
        # cannot recover it.
        @test_throws ArgumentError generalize(
            ContactMatrix([0.5 0.0; 0.3 0.4], age, [0.0, 100.0]), ses; distribution=[0.5, 0.5])
        # An empty group with no contacts lifts and stays empty.
        g = generalize(empty, ses, [0.0 0.0; 5e8 5e8])
        @test population(recovered(g)) == N0
        @test entrywise(matrix(recovered(g)), matrix(empty))
    end

    @testset "reciprocity is checked pair by pair, and the lift is exactly reciprocal" begin
        # Group 1's pair is 15% off: within 1e-8 of reciprocal as a whole matrix.
        skewed = ContactMatrix([2.0 3.0; 3.5 4e9] ./ transpose(N), age, N)
        @test_throws ArgumentError generalize(skewed, ses; distribution=[0.5, 0.5])
        # 1e-10 off: accepted. The lift splits the symmetrised totals, so it is reciprocal
        # and coarsens back to ↔ of its input.
        near = ContactMatrix([2.0 3.0; 3.0 * (1 + 1e-10) 4e9] ./ transpose(N), age, N)
        g = generalize(near, ses; distribution=[0.3, 0.7])
        @test entrywise(counts(g), transpose(counts(g)))
        @test entrywise(matrix(recovered(g)), matrix(↔(near)))
    end

    @testset "distributions and kernels are rescaled to sum to one" begin
        near_one = [0.5, 0.5 + 5e-9]
        @test isapprox(sum(RandomMixing(near_one).distribution), 1.0; atol=1e-15)
        @test_throws ArgumentError RandomMixing([0.5, 0.6])

        reciprocal = ContactMatrix([50.0 30.0; 30.0 80.0] ./ transpose([100.0, 200.0]),
                                   age, [100.0, 200.0])
        for mixing in (RandomMixing(near_one),
                       BlockMixing([0.25 (0.25 + 1e-9); 0.25 0.25]),
                       AssortativeDimensionMixing([0.5, 0.5 + 1e-9], [0.6, 0.6]))
            g = generalize(reciprocal, ses; distribution=near_one, mixing=mixing)
            @test entrywise(matrix(recovered(g)), matrix(reciprocal))
            @test entrywise(population(recovered(g)), population(reciprocal))
            @test entrywise(counts(g), transpose(counts(g)))
        end
    end

    @testset "constrained lift: source population checked group by group" begin
        product = age × ses
        partial(pop) = SourceStratifiedContactMatrix(
            [0.1 0.1 1e-9 1e-9; 0.2 0.2 4.0 4.0], age, product, pop)
        off = partial([7.5, 7.5, 5e8, 5e8])   # sums to [15, 1e9]
        @test_throws ArgumentError align_source_stratified_matrix(off, base)
        @test_throws ArgumentError base ⊠ ConstrainedGeneralizedLift(off)

        skewed = ContactMatrix([2.0 3.0; 3.5 4e9] ./ transpose(N), age, N)
        @test_throws ArgumentError skewed ⊠ ConstrainedGeneralizedLift(partial([5.0, 5.0, 5e8, 5e8]))

        full = base ⊠ ConstrainedGeneralizedLift(partial([5.0, 5.0 + 1e-8, 5e8, 5e8]))
        @test entrywise(matrix(recovered(full)), matrix(base))
        @test entrywise(population(recovered(full)), N)
        @test entrywise(counts(full), transpose(counts(full)))
    end
end

@testset "Utilities" begin
    p = AgePartition([0, 18, 65])
    pop = [1000.0, 3000.0, 500.0]
    M = [2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5]
    cm = ContactMatrix(M, p, pop)

    # Per capita conversion divides by the *contactee* (row) population, matching
    # socialmixr's `per_capita` once the row/column conventions are aligned.
    cm_pc = to_per_capita(cm)
    @test cm_pc.semantics isa PerCapitaRate
    @test matrix(cm_pc) ≈ [M[i, j] / pop[i] for i in 1:3, j in 1:3]

    # Counts conversion
    cm_counts = to_counts(cm)
    @test cm_counts.semantics isa ContactCounts
    @test matrix(cm_counts) ≈ [M[i, j] * pop[j] for i in 1:3, j in 1:3]

    # Conversions dispatch on the semantics of their input, so counts → means is
    # `to_mean_contacts`, and counts → per-capita divides by both populations.
    @test matrix(to_mean_contacts(cm_counts)) ≈ M
    @test matrix(to_per_capita(cm_counts)) ≈ [M[i, j] / pop[i] for i in 1:3, j in 1:3]

    # Zero-population guards are per-direction: `to_counts` rescales columns,
    # `to_per_capita` rescales rows.
    @test_throws ArgumentError to_counts(
        ContactMatrix([0.0 1.0; 0.0 0.0], AgePartition([0, 18]), [10.0, 0.0])
    )
    @test_throws ArgumentError to_per_capita(
        ContactMatrix([0.0 0.0; 1.0 0.0], AgePartition([0, 18]), [10.0, 0.0])
    )

    # Spectral radius
    sr = spectral_radius(cm)
    @test sr > 0
    @test sr ≈ maximum(abs.(eigvals(M)))
end

# Derivative rules for the spectral radius (ext/ContACTForwardDiffExt.jl,
# ext/ContACTChainRulesCoreExt.jl), all built on `ContACT._dominant_eigentriple`.
@testset "Spectral radius derivatives" begin
    SR = ContACT._spectral_radius
    function central_difference(f, X; h=1e-6)
        map(CartesianIndices(X)) do k
            Xp = copy(X); Xp[k] += h
            Xm = copy(X); Xm[k] -= h
            (f(Xp) - f(Xm)) / 2h
        end
    end
    X = [2.0 1.0 0.5; 0.3 3.0 1.0; 0.7 0.2 1.5]
    g = ForwardDiff.gradient(SR, X)

    @testset "ForwardDiff matches central differences" begin
        @test g ≈ central_difference(SR, X) atol = 1e-7
    end

    @testset "ChainRules forward and reverse rules agree with ForwardDiff" begin
        ρ_val, pullback = rrule(SR, X)
        @test ρ_val ≈ SR(X) rtol = 1e-12
        @test pullback(1.0)[2] ≈ g rtol = 1e-12
        @test pullback(2.5)[2] ≈ 2.5 .* g rtol = 1e-12
        Ẋ = [0.1 -0.4 0.2; 0.3 0.0 -0.1; 0.5 0.2 0.7]
        ρ_fwd, dρ = frule((NoTangent(), Ẋ), SR, X)
        @test ρ_fwd ≈ SR(X) rtol = 1e-12
        @test dρ ≈ sum(g .* Ẋ) atol = 1e-12
    end

    @testset "an eigenvalue -ρ of equal modulus does not block the derivative" begin
        # [0 a; b 0] has eigenvalues ±√(ab); ρ = √(ab) is simple.
        a, b = 2.0, 3.0
        A = [0.0 a; b 0.0]
        gA = ForwardDiff.gradient(SR, A)
        @test gA[1, 2] ≈ b / (2sqrt(a * b)) rtol = 1e-10
        @test gA[2, 1] ≈ a / (2sqrt(a * b)) rtol = 1e-10
        # Forward differences keep the matrix nonnegative. A negative diagonal entry
        # would let -√(ab) overtake in modulus, so central differences do not apply.
        h = 1e-7
        forward_difference = map(CartesianIndices(A)) do k
            Ap = copy(A); Ap[k] += h
            (SR(Ap) - SR(A)) / h
        end
        @test gA ≈ forward_difference atol = 1e-6
    end

    @testset "a reducible matrix with a simple dominant eigenvalue" begin
        # Right eigenvector (1, 0), left eigenvector (1, 1) for ρ = 2.
        @test ForwardDiff.gradient(SR, [2.0 1.0; 0.0 1.0]) ≈ [1.0 0.0; 1.0 0.0] atol = 1e-12
    end

    @testset "no derivative where ρ is not differentiable" begin
        @test_throws ArgumentError ForwardDiff.gradient(SR, Matrix(1.0I, 2, 2))
        @test_throws ArgumentError ForwardDiff.gradient(SR, zeros(2, 2))
        @test_throws ArgumentError rrule(SR, Matrix(1.0I, 2, 2))
    end

    @testset "R₀ and the type-reproduction number through ForwardDiff" begin
        p = AgePartition([0, 18, 65])
        cm = ↔(ContactMatrix([2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5], p,
                             [1000.0, 3000.0, 500.0]))
        # R₀ is linear in transmissibility, so its derivative is R₀ at β = 1.
        @test ForwardDiff.derivative(β -> basic_reproduction_number(cm; transmissibility=β), 0.3) ≈
              basic_reproduction_number(cm) rtol = 1e-10
        T(β) = type_reproduction_number(cm, [1]; transmissibility=β)
        @test ForwardDiff.derivative(T, 0.1) ≈ (T(0.1 + 1e-6) - T(0.1 - 1e-6)) / 2e-6 rtol = 1e-6
    end

    @testset "the Float64 value is unchanged" begin
        @test SR(X) == maximum(abs.(eigvals(X)))
    end
end

# The same derivatives through every supported AD package, called through
# DifferentiationInterface. Each package reaches the spectral radius through its own
# extension in ext/.
@testset "Spectral radius derivatives on every AD backend" begin
    SR = ContACT._spectral_radius
    X = [2.0 1.0 0.5; 0.3 3.0 1.0; 0.7 0.2 1.5]
    gX = last(rrule(SR, X))(1.0)[2]
    cm = ↔(ContactMatrix([2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5], AgePartition([0, 18, 65]),
                         [1000.0, 3000.0, 500.0]))
    # `cm` is passed as a constant argument rather than captured: Enzyme cannot
    # prove that a closure over it leaves it unchanged.
    R0(b, cm) = basic_reproduction_number(cm; transmissibility=b[1])
    Tr(b, cm) = type_reproduction_number(cm, [1]; transmissibility=b[1])
    dTr = (Tr([0.1 + 1e-6], cm) - Tr([0.1 - 1e-6], cm)) / 2e-6
    # With K = β·[2 1; 1 2] and target group 1, Tg = 2β + β²/(1 - 2β) and the effort is
    # 0.6·(1 - 1/Tg); at β = 0.4, Tg = 1.6 and dTg/dβ = 14, so d(effort)/dβ = 0.6·14/1.6².
    cm_effort = ContactMatrix([2.0 1.0; 1.0 2.0], CategoricalPartition(:sep, ["low", "high"]),
                              [600.0, 400.0])
    effort(b, cm) = control_effort(cm, [1]; transmissibility=b[1])
    # Σ W∘H for H = reduce_onto(K, ι), with ι = [4, 1] keeping groups 4 and 1 in that
    # order. With X = (I - K_ee)⁻¹ K_ek and Y = K_ke (I - K_ee)⁻¹, the gradient is W on
    # the kept block, W Xᵀ and Yᵀ W on the off-diagonal blocks, and Yᵀ W Xᵀ on K_ee.
    K4 = [0.2 0.5 0.1 0.0; 0.1 0.3 0.4 0.2; 0.3 0.6 0.1 0.0; 0.0 0.2 0.3 0.4]
    ι4 = FinFunction([4, 1], 4)
    reduced(K, ι) = sum(reduce_onto(K, ι) .* [1.0 2.0; 3.0 4.0])
    # The same with eliminate_groups, which keeps groups 1 and 4 in increasing order.
    eliminated(K, groups) = sum(eliminate_groups(K, groups) .* [1.0 2.0; 3.0 4.0])
    gK4_eliminated = let k = [1, 4], e = [2, 3], W = [1.0 2.0; 3.0 4.0]
        A = I - K4[e, e]
        Xk = A \ K4[e, k]
        Yk = K4[k, e] / A
        G = zeros(4, 4)
        G[k, k] = W
        G[k, e] = W * Xk'
        G[e, k] = Yk' * W
        G[e, e] = Yk' * W * Xk'
        G
    end
    gK4 = let k = [4, 1], e = [2, 3], W = [1.0 2.0; 3.0 4.0]
        A = I - K4[e, e]
        Xk = A \ K4[e, k]
        Yk = K4[k, e] / A
        G = zeros(4, 4)
        G[k, k] = W
        G[k, e] = W * Xk'
        G[e, k] = Yk' * W
        G[e, e] = Yk' * W * Xk'
        G
    end
    # R₀ of the symmetrised matrix as one contact rate varies, so the derivative passes
    # through ↔ and through building a ContactMatrix.
    function R0_sym(b, data)
        M_b = data.M .+ b[1] .* data.E
        basic_reproduction_number(↔(ContactMatrix(M_b, data.partition, data.population)))
    end
    # `b` is entry [1, 2]; at b = 1 the matrix is the one used for `cm` above.
    sym_data = (M=[2.0 0.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5], E=[0.0 1.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0],
                partition=AgePartition([0, 18, 65]), population=[1000.0, 3000.0, 500.0])
    dR0_sym = (R0_sym([1.0 + 1e-6], sym_data) - R0_sym([1.0 - 1e-6], sym_data)) / 2e-6
    backends = [
        "ForwardDiff" => DI.AutoForwardDiff(),
        "ReverseDiff" => DI.AutoReverseDiff(),
        "ReverseDiff, compiled tape" => DI.AutoReverseDiff(compile=true),
        "Mooncake" => DI.AutoMooncake(),
        "Enzyme, reverse mode" => DI.AutoEnzyme(mode=Enzyme.Reverse),
        "Enzyme, forward mode" => DI.AutoEnzyme(mode=Enzyme.Forward),
    ]
    # DifferentiationInterface does not compile a ReverseDiff tape when given constant
    # data, so the "compiled tape" entry runs plain ReverseDiff; compiled tapes are
    # tested directly below.
    @testset "$name" for (name, backend) in backends
        value, gradient = DI.value_and_gradient(SR, backend, X)
        @test value == SR(X)
        @test gradient ≈ gX rtol = 1e-10
        # R₀ is linear in transmissibility, so its derivative is R₀ at β = 1.
        @test DI.gradient(R0, backend, [0.3], DI.Constant(cm)) ≈ [basic_reproduction_number(cm)] rtol = 1e-10
        @test DI.gradient(Tr, backend, [0.1], DI.Constant(cm)) ≈ [dTr] rtol = 1e-6
        @test DI.gradient(effort, backend, [0.4], DI.Constant(cm_effort)) ≈ [0.6 * 14 / 1.6^2] rtol = 1e-10
        @test DI.gradient(reduced, backend, K4, DI.Constant(ι4)) ≈ gK4 rtol = 1e-10
        # The eliminated groups are listed out of order on purpose.
        @test DI.gradient(eliminated, backend, K4, DI.Constant([3, 2])) ≈ gK4_eliminated rtol = 1e-10
        # A ContactMatrix built inside the function holds constant data next to the
        # differentiated matrix, so Enzyme needs runtime activity here.
        sym_backend = backend isa DI.AutoEnzyme ?
            DI.AutoEnzyme(mode=Enzyme.set_runtime_activity(backend.mode)) : backend
        @test DI.gradient(R0_sym, sym_backend, [1.0], DI.Constant(sym_data)) ≈ [dR0_sym] rtol = 1e-6
    end
end

# The final-size solvers find their roots by iteration and take one Newton step from the
# root, which gives the implicit-function-theorem derivative.
@testset "Final-size derivatives on every AD backend" begin
    # A central difference, as the reference where there is no closed form.
    function central_difference(f, x, data; h=1e-6)
        g = similar(x)
        for i in eachindex(x)
            e = zero(x)
            e[i] = h
            g[i] = (f(x + e, data) - f(x - e, data)) / 2h
        end
        g
    end
    τ_weighted(K, data) = sum(data.w .* solve_final_size_vector(K, data.π))
    # With one group, τ = t solves t = 1 - exp(-m t), so dτ/dm = t(1 - t) / (1 - m(1 - t)).
    t = solve_final_size_scalar(2.5)
    one_group = (π=[1.0], w=[1.0])
    d_one_group = [t * (1 - t) / (1 - 2.5 * (1 - t));;]
    # Two disconnected groups with the same K_jj = 1.8, so the dominant eigenvalue of K is
    # repeated. Each τⱼ = t, and with J = 1 - 1.8(1 - t) the implicit function theorem
    # gives dτⱼ/dKⱼⱼ = t(1 - t)/J and dτⱼ/dKᵢⱼ = (1 - t) t πᵢ/πⱼ / J.
    t = solve_final_size_scalar(1.8)
    J = 1 - 1.8 * (1 - t)
    two_groups = (π=[0.4, 0.6], w=[1.0, 2.0])
    d_two_groups = [t * (1 - t) / J               2 * (1 - t) * t * 0.4 / 0.6 / J;
                    (1 - t) * t * 0.6 / 0.4 / J   2 * t * (1 - t) / J]
    K3 = [2.0 0.5 0.3; 0.4 1.5 0.6; 0.2 0.7 1.8]
    three_groups = (π=[0.3, 0.5, 0.2], w=[1.0, 2.0, 3.0])
    empty_group = (π=[0.6, 0.0, 0.4], w=[1.0, 2.0, 3.0])
    π_weighted(π, data) = sum(data.w .* solve_final_size_vector(data.K, π))
    both_ends(b) = sum(b.lower) + 2 * sum(b.upper)
    col_bounds(K, π) = both_ends(final_size_bounds(K, π; info=:col))
    row_bounds(K, π) = both_ends(final_size_bounds(K, π; info=:row))
    total_row(K, π) = both_ends(total_final_size_bounds(K, π; info=:row))
    total_row_π(π, K) = both_ends(total_final_size_bounds(K, π; info=:row))
    total_col(K, π) = both_ends(total_final_size_bounds(K, π; info=:col))
    total_col_π(π, K) = both_ends(total_final_size_bounds(K, π; info=:col))
    matrices = [↔(ContactMatrix([2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5], AgePartition([0, 18, 65]),
                                [1000.0, 3000.0, 500.0])),
                ↔(ContactMatrix([1.0 0.4 0.1; 0.4 2.0 0.3; 0.1 0.3 0.9], AgePartition([0, 18, 65]),
                                [500.0, 1500.0, 800.0]))]
    function uncertainty(b, matrices)
        r = epidemic_uncertainty(matrices; transmissibility=b[1])
        both_ends(r.r0) + both_ends(r.final_size)
    end
    π3 = three_groups.π
    references = (
        three_groups = central_difference(τ_weighted, K3, three_groups),
        empty_group = central_difference(τ_weighted, K3, empty_group),
        π = central_difference(π_weighted, π3, (K=K3, w=three_groups.w); h=2e-7),
        col_bounds = central_difference(col_bounds, K3, π3),
        row_bounds = central_difference(row_bounds, K3, π3),
        total_row = central_difference(total_row, K3, π3),
        total_row_π = central_difference(total_row_π, π3, K3; h=2e-7),
        total_col = central_difference(total_col, K3, π3),
        total_col_π = central_difference(total_col_π, π3, K3; h=2e-7),
        uncertainty = central_difference(uncertainty, [0.6], matrices),
    )
    backends = [
        "ForwardDiff" => DI.AutoForwardDiff(),
        "ReverseDiff" => DI.AutoReverseDiff(),
        "Mooncake" => DI.AutoMooncake(),
        "Enzyme, reverse mode" => DI.AutoEnzyme(mode=Enzyme.Reverse),
        "Enzyme, forward mode" => DI.AutoEnzyme(mode=Enzyme.Forward),
    ]
    # DifferentiationInterface does not compile a ReverseDiff tape when given constant
    # data, so the "compiled tape" entry runs plain ReverseDiff; compiled tapes are
    # tested directly below.
    @testset "$name" for (name, backend) in backends
        gradient(f, x, data) = DI.gradient(f, backend, x, DI.Constant(data))
        @test gradient(τ_weighted, [2.5;;], one_group) ≈ d_one_group rtol = 1e-10
        @test gradient(τ_weighted, [1.8 0.0; 0.0 1.8], two_groups) ≈ d_two_groups rtol = 1e-10
        # Below the threshold the final size is 0 near K, so its derivative is 0.
        @test gradient(τ_weighted, [0.4 0.2; 0.3 0.5], (π=[0.3, 0.7], w=[1.0, 2.0])) == zeros(2, 2)
        @test gradient(τ_weighted, K3, three_groups) ≈ references.three_groups atol = 1e-7
        @test gradient(τ_weighted, K3, empty_group) ≈ references.empty_group atol = 1e-7
        @test gradient(π_weighted, π3, (K=K3, w=three_groups.w)) ≈ references.π atol = 1e-7
        @test gradient(col_bounds, K3, π3) ≈ references.col_bounds atol = 1e-7
        @test gradient(row_bounds, K3, π3) ≈ references.row_bounds atol = 1e-7
        @test gradient(total_row, K3, π3) ≈ references.total_row atol = 1e-7
        @test gradient(total_row_π, π3, K3) ≈ references.total_row_π atol = 1e-7
        @test gradient(total_col, K3, π3) ≈ references.total_col atol = 1e-7
        @test gradient(total_col_π, π3, K3) ≈ references.total_col_π atol = 1e-7
        @test gradient(uncertainty, [0.6], matrices) ≈ references.uncertainty atol = 1e-7
    end
end

# A compiled ReverseDiff tape is recorded at one input and can be run at others. Each
# function below is recorded at `x_record` and run at `x_run`, and the gradient must be
# the one at `x_run`. DifferentiationInterface records and runs at the same point, so the
# testset above cannot detect a gradient left over from recording.
# Coarsening allocates its arrays with the input's element types, and so does the unit
# conversion around it, so every backend can differentiate through ↓. Its zero-population
# guards test values only, since ForwardDiff's Dual compares its partials as well.
@testset "Coarsening derivatives on every AD backend" begin
    eth(levels) = CategoricalPartition(:eth, levels;
        participant_col=:part_eth, contact_col=:cnt_eth)
    fine = eth(["a", "b", "c", "d"])
    f = PartitionMap(fine, eth(["X", "Y", "Z"]), [1, 2, 1, 2])
    M0 = [2.0 1.0 0.5 0.2; 1.0 3.0 1.0 0.4; 0.5 1.0 1.5 0.3; 0.2 0.4 0.3 1.0]
    E = zeros(4, 4); E[1, 2] = 1.0; E[3, 4] = 0.5
    N0 = [100.0, 250.0, 80.0, 40.0]
    W = [1.0 2.0 3.0; 4.0 5.0 6.0; 7.0 8.0 9.0]

    # The data go through DI.Constant rather than being captured: Enzyme cannot prove a
    # closure over local variables read-only. `conv` is applied before coarsening.
    data(h; M=M0, fine=fine, conv=identity) = (M=M, E=E, N=N0, fine=fine, h=h, W=W, conv=conv)
    # with respect to matrix entries
    entries(b, d) =
        sum(matrix(d.conv(ContactMatrix(d.M .+ b[1] .* d.E, d.fine, d.N)) ↓ d.h) .* d.W)
    # with respect to the population
    pops(N, d) = sum(matrix(d.conv(ContactMatrix(d.M, d.fine, N)) ↓ d.h) .* d.W)

    central(F, x, d) = [(F(x .+ 1e-6 .* (eachindex(x) .== k), d) -
                         F(x .- 1e-6 .* (eachindex(x) .== k), d)) / 2e-6 for k in eachindex(x)]
    # one-sided, for a population at zero, which cannot go negative
    forward(F, x, d) = [(F(x .+ 1e-6 .* (eachindex(x) .== k), d) - F(x, d)) / 1e-6
                        for k in eachindex(x)]

    mapped, plain = data(mapped_partition_map(f)), data(f)
    counts = data(mapped_partition_map(f); conv=to_counts)
    # An age partition holds floating-point limits, which Enzyme cannot prove constant,
    # so with Enzyme it needs runtime activity; a categorical partition does not.
    age = AgePartition([0, 5, 18, 65])
    aged = data(PartitionMap(age, AgePartition([0, 18, 65]), [1, 1, 2, 3]); fine=age)
    # A zero-population group with a zero participant column, merged with another
    # group (shared) or alone in its coarse group (own), in two representations.
    Mz = copy(M0); Mz[:, 4] .= 0.0
    Nz = [100.0, 250.0, 80.0, 0.0]
    zero_cases = [data(PartitionMap(fine, eth(["X", "Y", "Z"]), map); M=Mz, conv=conv)
                  for map in ([1, 2, 1, 2], [1, 2, 1, 3]), conv in (identity, to_counts)]

    backends = [
        "ForwardDiff" => DI.AutoForwardDiff(),
        "ReverseDiff" => DI.AutoReverseDiff(),
        "ReverseDiff, compiled tape" => DI.AutoReverseDiff(compile=true),
        "Mooncake" => DI.AutoMooncake(),
        "Enzyme, reverse mode" => DI.AutoEnzyme(mode=Enzyme.Reverse),
        "Enzyme, forward mode" => DI.AutoEnzyme(mode=Enzyme.Forward),
    ]
    runtime(backend) = backend isa DI.AutoEnzyme ?
        DI.AutoEnzyme(mode=Enzyme.set_runtime_activity(backend.mode)) : backend
    # DifferentiationInterface does not compile a ReverseDiff tape when given constant
    # data, so the "compiled tape" entry runs plain ReverseDiff; compiled tapes are
    # tested directly below.
    @testset "$name" for (name, backend) in backends
        g = DI.gradient(entries, backend, [0.3], DI.Constant(mapped))
        @test g ≈ central(entries, [0.3], mapped) rtol = 1e-6
        @test g ≈ DI.gradient(entries, backend, [0.3], DI.Constant(plain)) rtol = 1e-12
        @test DI.gradient(entries, backend, [0.3], DI.Constant(counts)) ≈
              central(entries, [0.3], counts) rtol = 1e-6
        @test DI.gradient(pops, backend, N0, DI.Constant(mapped)) ≈
              central(pops, N0, mapped) rtol = 1e-5
        # In ContactCounts the coarsened matrix depends on the population only through
        # the conversion from MeanContacts, which this exercises.
        @test DI.gradient(pops, backend, N0, DI.Constant(counts)) ≈
              central(pops, N0, counts) rtol = 1e-5
        @test DI.gradient(entries, runtime(backend), [0.3], DI.Constant(aged)) ≈
              central(entries, [0.3], aged) rtol = 1e-6
        @test DI.gradient(pops, runtime(backend), N0, DI.Constant(aged)) ≈
              central(pops, N0, aged) rtol = 1e-5
        for d in zero_cases
            @test DI.gradient(pops, runtime(backend), Nz, DI.Constant(d)) ≈
                  forward(pops, Nz, d) rtol = 1e-4 atol = 1e-9
        end
    end

    # A compiled tape replays the branch it recorded, so it is valid only while the same
    # coarse groups are empty. Recorded and run at different positive populations it is
    # right. Recorded with coarse group Z = {c, d} empty and run with it populated, it
    # returns zeros for c and d, whose weights within Z then vary.
    compiled_gradient(F, d, recorded, run) =
        ReverseDiff.gradient!(similar(run), ReverseDiff.compile(
            ReverseDiff.GradientTape(x -> F(x, d), recorded)), run)
    moved = [120.0, 200.0, 90.0, 60.0]
    @test compiled_gradient(pops, mapped, N0, moved) ≈ central(pops, moved, mapped) rtol = 1e-5
    own = data(PartitionMap(fine, eth(["X", "Y", "Z"]), [1, 2, 3, 3]))
    g_stale = compiled_gradient(pops, own, [100.0, 250.0, 0.0, 0.0], N0)
    @test g_stale[3:4] == [0.0, 0.0]
    @test !isapprox(g_stale, central(pops, N0, own); rtol=1e-3)
    # The same holds for a fine group under a unit conversion. With x = (c, n) the
    # contact counts and population of group q in ContactCounts, recorded with q empty
    # and run with it populated, the coarse group stays populated throughout, yet the
    # derivative with respect to c is 0 where plain ReverseDiff gives 2.
    two = eth(["p", "q"])
    merge = PartitionMap(two, eth(["pq"]), [1, 1])
    q_counts(x) = sum(matrix(ContactMatrix([4.0 x[1]; 2.0 x[1]], two, [5.0, x[2]],
                                           ContactCounts()) ↓ merge))
    stale_q = ReverseDiff.gradient!(zeros(2), ReverseDiff.compile(
        ReverseDiff.GradientTape(q_counts, [0.0, 0.0])), [1.0, 3.0])
    @test stale_q[1] == 0.0
    @test ReverseDiff.gradient(q_counts, [1.0, 3.0])[1] ≈ 2.0
end

# Refinement and population transport allocate with the input's element types too, and
# refinement's partition map is built in a helper the AD extensions treat as constant.
@testset "Refinement and transport derivatives on every AD backend" begin
    backends = [
        "ForwardDiff" => DI.AutoForwardDiff(),
        "ReverseDiff" => DI.AutoReverseDiff(),
        "Mooncake" => DI.AutoMooncake(),
        "Enzyme, reverse mode" => DI.AutoEnzyme(mode=Enzyme.set_runtime_activity(Enzyme.Reverse)),
        "Enzyme, forward mode" => DI.AutoEnzyme(mode=Enzyme.set_runtime_activity(Enzyme.Forward)),
    ]
    central(F, x, d) = [(F(x .+ 1e-6 .* (eachindex(x) .== k), d) -
                         F(x .- 1e-6 .* (eachindex(x) .== k), d)) / 2e-6 for k in eachindex(x)]
    W4 = reshape(collect(1.0:16.0), 4, 4)

    # refine: the fine population must aggregate to the coarse one, so the population
    # direction moves people between the two fine groups of one coarse group.
    rdata(conv) = (M=[2.0 1.0; 1.0 3.0], E=[0.0 1.0; 1.0 0.0], coarse=AgePartition([0, 18]),
                   Nc=[300.0, 500.0], fine=AgePartition([0, 5, 18, 65]),
                   N=[100.0, 200.0, 300.0, 200.0], move=[1.0, -1.0, 0.0, 0.0], W=W4, conv=conv)
    r_entries(b, d) = sum(matrix(refine(d.conv(ContactMatrix(d.M .+ b[1] .* d.E, d.coarse, d.Nc)),
                                        d.fine, d.N)) .* d.W)
    r_split(t, d) = sum(matrix(refine(d.conv(ContactMatrix(d.M, d.coarse, d.Nc)),
                                      d.fine, d.N .+ t[1] .* d.move)) .* d.W)

    # transport_population, away from the identity and at it, in every representation
    eth(levels) = CategoricalPartition(:eth, levels;
        participant_col=:part_eth, contact_col=:cnt_eth)
    NF = [100.0, 250.0, 80.0, 40.0]
    tdata(conv) = (M=[2.0 1.0 0.5 0.2; 1.0 3.0 1.0 0.4; 0.5 1.0 1.5 0.3; 0.2 0.4 0.3 1.0],
                   fine=eth(["a", "b", "c", "d"]), N=NF, W=W4, conv=conv)
    t_target(N, d) = sum(matrix(transport_population(d.conv(ContactMatrix(d.M, d.fine, d.N)), N)) .* d.W)

    @testset "$name" for (name, backend) in backends
        for conv in (identity, to_counts)
            d = rdata(conv)
            @test DI.gradient(r_entries, backend, [0.3], DI.Constant(d)) ≈
                  central(r_entries, [0.3], d) rtol = 1e-6
            @test DI.gradient(r_split, backend, [0.0], DI.Constant(d)) ≈
                  central(r_split, [0.0], d) rtol = 1e-5 atol = 1e-12
        end
        for conv in (identity, to_counts, to_per_capita)
            d = tdata(conv)
            away = [130.0, 300.0, 70.0, 50.0]
            @test DI.gradient(t_target, backend, away, DI.Constant(d)) ≈
                  central(t_target, away, d) rtol = 1e-5 atol = 1e-12
            # At the source population itself the entries are bitwise the input's, and
            # the derivative is still the transport's.
            @test DI.gradient(t_target, backend, NF, DI.Constant(d)) ≈
                  central(t_target, NF, d) rtol = 1e-5 atol = 1e-12
        end
    end
end

# Building a matrix from an activity vector keeps the input's number type, so the lift
# can be differentiated with respect to the activity and the population.
@testset "Proportionate mixing derivatives on every AD backend" begin
    q = CategoricalPartition(:activity, ["q1", "q2", "q3"])
    a0, N0 = [0.5, 1.5, 2.0], [100.0, 30.0, 60.0]

    # Integers become floats, and other number types are kept. Over ℚ the lift is exact,
    # and each column of the matrix sums to that group's activity.
    @test eltype(matrix(proportionate_mixing([1, 3, 4], [100, 30, 60], q))) == Float64
    exact = proportionate_mixing(Rational.(a0), Rational.(N0), q)
    @test eltype(matrix(exact)) == Rational{Int}
    @test vec(sum(matrix(exact); dims=1)) == Rational.(a0)

    # `op` is applied to the lift. The data go through DI.Constant rather than being
    # captured: Enzyme cannot prove a closure over local variables read-only.
    data(op, W; partition=q) = (a=a0, N=N0, partition=partition, op=op, W=W)
    activity(a, d) = sum(matrix(d.op(proportionate_mixing(a, d.N, d.partition))) .* d.W)
    pops(N, d) = sum(matrix(d.op(proportionate_mixing(d.a, N, d.partition))) .* d.W)
    central(F, x, d) = [(F(x .+ 1e-6 .* (eachindex(x) .== k), d) -
                         F(x .- 1e-6 .* (eachindex(x) .== k), d)) / 2e-6 for k in eachindex(x)]

    W = [1.0 2.0 3.0; 4.0 5.0 6.0; 7.0 8.0 9.0]
    plain = data(identity, W)
    # The lift is reciprocal, so ↔ fixes it and fixes its derivative too.
    symmetrised = data(↔, W)
    # An AgePartition holds floating-point limits, so Enzyme needs runtime activity.
    aged = data(identity, W; partition=AgePartition([0, 18, 65]))
    # Gate A on the map onto one group (`weightedCoarsen_proportionate_nonneg`): the
    # coarsened lift is the lift of the coarsened activity, a single entry holding the
    # population-weighted mean activity ā = Σ aₖNₖ / Σ Nₖ. Hence ∂ā/∂a = N / ΣN and
    # ∂ā/∂N = (a - ā) / ΣN, exactly.
    one_group = PartitionMap(q, CategoricalPartition(:activity, ["all"]), [1, 1, 1])
    coarse = data(Base.Fix2(↓, one_group), ones(1, 1))
    ā = sum(a0 .* N0) / sum(N0)

    backends = [
        "ForwardDiff" => DI.AutoForwardDiff(),
        "ReverseDiff" => DI.AutoReverseDiff(),
        "Mooncake" => DI.AutoMooncake(),
        "Enzyme, reverse mode" => DI.AutoEnzyme(mode=Enzyme.Reverse),
        "Enzyme, forward mode" => DI.AutoEnzyme(mode=Enzyme.Forward),
    ]
    runtime(backend) = backend isa DI.AutoEnzyme ?
        DI.AutoEnzyme(mode=Enzyme.set_runtime_activity(backend.mode)) : backend
    @testset "$name" for (name, backend) in backends
        for (F, x) in ((activity, a0), (pops, N0))
            g = DI.gradient(F, backend, x, DI.Constant(plain))
            @test g ≈ central(F, x, plain) rtol = 1e-6
            @test DI.gradient(F, backend, x, DI.Constant(symmetrised)) ≈ g rtol = 1e-10
            @test DI.gradient(F, runtime(backend), x, DI.Constant(aged)) ≈ g rtol = 1e-12
        end
        @test DI.gradient(activity, backend, a0, DI.Constant(coarse)) ≈ N0 ./ sum(N0) rtol = 1e-12
        @test DI.gradient(pops, backend, N0, DI.Constant(coarse)) ≈ (a0 .- ā) ./ sum(N0) rtol = 1e-10
        # A zero activity is valid, and the derivative there is the same.
        @test DI.gradient(activity, backend, [0.0, 1.5, 2.0], DI.Constant(coarse)) ≈
              N0 ./ sum(N0) rtol = 1e-12
    end

    # DifferentiationInterface does not compile a ReverseDiff tape when given constant
    # data, so the compiled tape is tested directly, recorded at one point and run at another.
    tape = ReverseDiff.compile(ReverseDiff.GradientTape(a -> activity(a, plain), a0))
    moved = [1.2, 0.3, 0.9]
    @test ReverseDiff.gradient!(similar(moved), tape, moved) ≈
          central(activity, moved, plain) rtol = 1e-6
end

# Open composition runs through Catlab's colimit code, which ForwardDiff and ReverseDiff
# run on their own number types.
@testset "Open composition derivatives on ForwardDiff and ReverseDiff" begin
    overlap = @relation (child, adult, elder) begin
        home(child, adult)
        work(adult, elder)
    end
    d = (Mh=[5.0 2.0; 4.0 4.5], Mw=[5.0 6.0; 1.5 2.0],
         ph=CategoricalPartition(:group, ["child", "adult"]),
         pw=CategoricalPartition(:group, ["adult", "elder"]),
         Nh=[100.0, 200.0], Nw=[200.0, 50.0], W=[1.0 2.0 3.0; 4.0 5.0 6.0; 7.0 8.0 9.0],
         diagram=overlap)
    glue(h, w, d) = ContactMatrix(oapply(d.diagram, [OpenContactMatrix(h, "child", "adult"),
                                                     OpenContactMatrix(w, "adult", "elder")]),
                                  MeanContacts())
    # The composite is [5x 2x 0; 4x 4.5x+5 6; 0 1.5 2]. Only home depends on x, so the
    # two boxes hold different number types, and the derivative is the W-weighted sum
    # of home's entries.
    entries(x, d) = sum(matrix(glue(ContactMatrix(d.Mh .* x[1], d.ph, d.Nh),
                                    ContactMatrix(d.Mw, d.pw, d.Nw), d)) .* d.W)
    # All three populations, with the adult one in both boxes. In ContactCounts entry
    # (i, j) is M[i, j]·N[j], so the derivative for N[j] is Σᵢ W[i, j]·M[i, j].
    pops(N, d) = sum(matrix(to_counts(glue(ContactMatrix(d.Mh, d.ph, N[1:2]),
                                           ContactMatrix(d.Mw, d.pw, N[2:3]), d))) .* d.W)
    N0 = [100.0, 200.0, 50.0]

    backends = ["ForwardDiff" => DI.AutoForwardDiff(), "ReverseDiff" => DI.AutoReverseDiff()]
    @testset "$name" for (name, backend) in backends
        @test DI.gradient(entries, backend, [1.0], DI.Constant(d)) ≈ [47.5] rtol = 1e-12
        @test DI.gradient(pops, backend, N0, DI.Constant(d)) ≈ [21.0, 63.5, 54.0] rtol = 1e-12
    end

    # A compiled tape gives the gradient at the point it is run at. The derivative of
    # Σ (M[i, j]·N[j])² for N[j] is 2·N[j]·Σᵢ M[i, j]², with column sums of M² of
    # [41, 96.5, 40], so it depends on the point.
    squares(N) = sum(abs2, matrix(to_counts(glue(ContactMatrix(d.Mh, d.ph, N[1:2]),
                                                 ContactMatrix(d.Mw, d.pw, N[2:3]), d))))
    tape = ReverseDiff.compile(ReverseDiff.GradientTape(squares, N0))
    moved = [80.0, 300.0, 70.0]
    @test ReverseDiff.gradient!(zeros(3), tape, moved) ≈ 2 .* moved .* [41.0, 96.5, 40.0] rtol = 1e-12

    # The adult population is differentiated in home and constant in work. A ForwardDiff
    # number carries its derivative, so the two populations differ and the gluing fails.
    one_sided(N) = sum(matrix(glue(ContactMatrix(d.Mh, d.ph, N),
                                   ContactMatrix(d.Mw, d.pw, d.Nw), d)))
    @test_throws ErrorException ForwardDiff.gradient(one_sided, d.Nh)
end

# Domain checks and zero-population guards read values only, so ForwardDiff does not
# reject a valid zero because of its partials, and integer populations are summed as
# floats.
@testset "zero boundaries under ForwardDiff, and integer populations" begin
    one_group = CategoricalPartition(:x, ["p"])
    # M = [t], N = [t] is valid for t ≥ 0; its counts are t², with derivative 0 at 0.
    @test ForwardDiff.derivative(
        t -> matrix(to_counts(ContactMatrix(fill(t, 1, 1), one_group, [t])))[1], 0.0) == 0.0
    # N = [-t] is valid for t ≤ 0, so approaching zero from below is allowed.
    @test ForwardDiff.derivative(
        t -> population(ContactMatrix(fill(1.0, 1, 1), one_group, [-t]))[1], 0.0) == -1.0
    # UInt8 populations are summed as floats rather than overflowing at 256.
    two = CategoricalPartition(:x, ["p", "q"])
    merge = PartitionMap(two, CategoricalPartition(:x, ["pq"]), [1, 1])
    cmu = ContactMatrix(UInt8[2 1; 1 3], two, UInt8[200, 100])
    @test population(cmu ↓ merge) == [300.0]
    @test matrix(cmu ↓ merge) ≈ fill((3 * 200 + 4 * 100) / 300, 1, 1)
    @test population(cmu ↓ merge) == population((cmu ↓ PartitionMap(two, two, [1, 2])) ↓ merge)
    # An identity transport of an integer matrix keeps every entry exactly.
    big_entry = ContactMatrix(fill(typemax(Int), 1, 1), one_group, [1])
    @test matrix(transport_population(big_entry, [1]))[1] === typemax(Int)
    # Float32 and Float16 fibre totals are summed in Float64, so a split that sums
    # exactly to a representable total is accepted and recovered.
    for (T, big) in ((Float32, 16_777_216), (Float16, 2048))
        three = AgePartition([0, 5, 10])
        whole = AgePartition([0])
        cmT = ContactMatrix(fill(T(2), 1, 1), whole, T[big + 2])
        split = T[big, 1, 1]
        refined = refine(cmT, three, split)
        @test eltype(population(refined)) == T
        @test population(refined ↓ PartitionMap(three, whole, [1, 1, 1])) == T[big + 2]
    end
end


@testset "a compiled ReverseDiff tape gives the gradient at the point it is run at" begin
    SR = ContACT._spectral_radius
    X = [2.0 1.0 0.5; 0.3 3.0 1.0; 0.7 0.2 1.5]
    cm = ↔(ContactMatrix([2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5], AgePartition([0, 18, 65]),
                         [1000.0, 3000.0, 500.0]))
    M = [2.0 0.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5]
    E = [0.0 1.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    K3 = [2.0 0.5 0.3; 0.4 1.5 0.6; 0.2 0.7 1.8]
    cases = [
        # A tracked array, and a plain array of tracked numbers built from it.
        "ρ(X)" => (SR, X, X .+ [0.5 0 0; 0 0 0.3; 0 0.2 0]),
        "ρ(X .* X)" => (Y -> SR(Y .* Y), X, X .+ [0.5 0 0; 0 0 0.3; 0 0.2 0]),
        # ρ depends nonlinearly on the input in both of these.
        "R₀ of ↔ as one contact rate varies" =>
            (b -> basic_reproduction_number(↔(ContactMatrix(M .+ b[1] .* E, cm.partition,
                                                            cm.population))), [1.0], [1.6]),
        "type reproduction number of two target groups" =>
            (b -> type_reproduction_number(cm, [1, 2]; transmissibility=b[1]), [0.05], [0.08]),
        "solve_final_size_scalar" => (p -> solve_final_size_scalar(p[1]), [2.0], [3.0]),
        "solve_final_size_ext" => (p -> solve_final_size_ext(p[1], p[2]), [2.0, 0.3], [3.0, 0.1]),
        "solve_final_size_vector" =>
            (K -> sum([1.0, 2.0, 3.0] .* solve_final_size_vector(K, [0.3, 0.5, 0.2])), K3, 1.2 .* K3),
        # Recorded above the epidemic threshold and run below it, where the gradient is 0.
        "solve_final_size_vector, run below the threshold" =>
            (K -> sum([1.0, 2.0, 3.0] .* solve_final_size_vector(K, [0.3, 0.5, 0.2])), K3, 0.2 .* K3),
        "final_size_bounds, row sums" =>
            (K -> sum(final_size_bounds(K, [0.3, 0.5, 0.2]; info=:row).upper), K3, 1.2 .* K3),
        "total_final_size_bounds as π varies" =>
            (π -> total_final_size_bounds(K3, π; info=:row).upper, [0.3, 0.5, 0.2], [0.7, 0.2, 0.1]),
        "epidemic_uncertainty" =>
            (b -> epidemic_uncertainty([cm]; transmissibility=b[1]).final_size.upper, [0.6], [0.8]),
    ]
    @testset "$name" for (name, (f, x_record, x_run)) in cases
        tape = ReverseDiff.compile(ReverseDiff.GradientTape(f, x_record))
        g = similar(x_run)
        ReverseDiff.gradient!(g, tape, x_run)
        @test g ≈ ForwardDiff.gradient(f, x_run) rtol = 1e-10
        # The recording point is far enough away that its gradient is a different one.
        @test !isapprox(ForwardDiff.gradient(f, x_record), ForwardDiff.gradient(f, x_run); rtol=1e-3)
    end
end

# Removing groups from a next-generation matrix (`eliminate_groups`): identity,
# composition, and the domain on which both routes of the composition are defined.
@testset "eliminate_groups: identity, composition and domain" begin
    using Random

    @testset "eliminating no groups is the identity, on fresh storage" begin
        K = [0.2 0.5 0.0; 0.1 0.3 0.4; 0.0 0.6 0.1]
        H = eliminate_groups(K, Int[])
        @test H == K
        H[1, 1] = 9.0
        @test K[1, 1] == 0.2
    end

    @testset "one eliminated group matches the closed form" begin
        a, b, c, d = 1.5, 0.4, 0.7, 0.6
        @test eliminate_groups([a b; c d], [2]) ≈ [a + b * c / (1 - d);;] rtol = 1e-14
        @test eliminate_groups([0.5 0.4; 0.7 1.6], [1]) ≈ [1.6 + 0.7 * 0.4 / 0.5;;] rtol = 1e-14
    end

    @testset "kept groups stay in increasing index order" begin
        K = [0.2 0.5 0.1; 0.1 0.3 0.4; 0.3 0.6 0.1]
        k = [1, 3]
        expected = K[k, k] + K[k, [2]] * K[[2], k] / (1 - K[2, 2])
        @test eliminate_groups(K, [2]) ≈ expected rtol = 1e-14
    end

    @testset "eliminating A then B equals eliminating A ∪ B, on the same domain" begin
        rng = Random.MersenneTwister(2026)
        n_defined = 0
        n_undefined = 0
        domain_disagreements = 0
        n_reordered = 0
        max_relative_error = 0.0
        attempt(f) = try
            f()
        catch err
            err isa ArgumentError || rethrow()
            nothing
        end
        for _ in 1:2000
            n = rand(rng, 3:7)
            K = rand(rng, n, n) .* (rand(rng, n, n) .< 0.7) .* (1.5 * rand(rng))
            perm = Random.randperm(rng, n)
            a = rand(rng, 1:n-2)
            b = rand(rng, 1:n-1-a)
            A, B = perm[1:a], perm[a+1:a+b]
            # B in the indices of the intermediate matrix, as the docstring states.
            kept_after_A = setdiff(1:n, A)
            B_intermediate = [count(<=(j), kept_after_A) for j in B]
            # eliminate_groups factorises its groups in sorted order, so the joint route
            # factorises `A ∪ B` in a different order from the stepwise route whenever
            # sorting changes `[A; B]`. Agreement of the values then rests on the quotient
            # formula together with invariance under relabelling the groups
            # (`eliminate_eliminate` and `eliminateBlock_reindex` in Elimination.lean),
            # not on the two factorisations performing the same arithmetic. That both
            # routes are defined on the same matrices is the M-matrix result this
            # testset pins, which is not formalised.
            n_reordered += sort([A; B]) != [A; B]
            joint = attempt(() -> eliminate_groups(K, [A; B]))
            stepwise = attempt(() -> eliminate_groups(eliminate_groups(K, A), B_intermediate))
            if (joint === nothing) != (stepwise === nothing)
                domain_disagreements += 1
            elseif joint === nothing
                n_undefined += 1
            else
                n_defined += 1
                max_relative_error = max(max_relative_error,
                                         norm(stepwise - joint) / max(1.0, norm(joint)))
            end
        end
        @test domain_disagreements == 0
        @test max_relative_error < 1e-10
        @test n_reordered > 1500
        # Both sides of the domain boundary are exercised.
        @test n_defined > 200
        @test n_undefined > 200
    end

    @testset "the domain is ρ(K_ee) < 1, not a condition on the diagonal" begin
        # Every diagonal entry of the eliminated block is below 1, but its ρ is 1.3.
        K = [1.0 0.1 0.1; 0.1 0.5 0.8; 0.1 0.8 0.5]
        @test_throws ArgumentError eliminate_groups(K, [2, 3])
        @test size(eliminate_groups(K ./ 2, [2, 3])) == (1, 1)
        # ρ(K_ee) exactly 1.
        @test_throws ArgumentError eliminate_groups([0.3 0.2; 0.1 1.0], [2])
        # A zero block is allowed: infections pass through it once.
        @test eliminate_groups([1.0 0.5 0.5; 0.5 0.0 0.0; 0.5 0.0 0.0], [2, 3]) ≈ [1.5;;] rtol = 1e-14
        # Eliminating every group leaves an empty matrix when ρ(K) < 1.
        @test size(eliminate_groups([0.2 0.1; 0.3 0.4], [1, 2])) == (0, 0)
        @test_throws ArgumentError eliminate_groups([2.0 0.1; 0.3 0.4], [1, 2])
        # Group 2 sustains transmission on its own but no chain from group 1 reaches it,
        # so the chains from group 1 alone would sum to a finite 1 + 0.4·0.7/0.5. The
        # function still throws, because ρ(K_ee) = 2 is the domain stated.
        @test_throws ArgumentError eliminate_groups([1.0 0.0 0.4; 0.0 2.0 0.0; 0.7 0.0 0.5], [2, 3])
    end

    @testset "the order in which groups are listed does not change the result" begin
        rng = Random.MersenneTwister(7)
        for _ in 1:200
            n = rand(rng, 3:7)
            K = rand(rng, n, n) .* (0.4 / n)
            groups = Random.randperm(rng, n)[1:rand(rng, 1:n-1)]
            @test eliminate_groups(K, groups) == eliminate_groups(K, reverse(groups))
        end
    end

    @testset "invalid inputs are rejected" begin
        K = [0.2 0.5; 0.1 0.3]
        @test_throws DimensionMismatch eliminate_groups([0.2 0.5 0.1; 0.1 0.3 0.4], [1])
        @test_throws ArgumentError eliminate_groups([0.2 -0.5; 0.1 0.3], [1])
        @test_throws ArgumentError eliminate_groups([0.2 NaN; 0.1 0.3], [1])
        @test_throws ArgumentError eliminate_groups(K, [1, 1])
        @test_throws ArgumentError eliminate_groups(K, [3])
        @test_throws ArgumentError eliminate_groups(K, [0])
    end

    @testset "type_reproduction_number is ρ after eliminating the non-target groups" begin
        g3 = CategoricalPartition(:g, ["a", "b", "c"])
        cm3 = ContactMatrix([1.0 0.1 0.1; 0.1 0.5 0.8; 0.1 0.8 0.5], g3, [1.0, 1.0, 1.0])
        K = next_generation_matrix(cm3; transmissibility=0.5)
        @test type_reproduction_number(cm3, [1]; transmissibility=0.5) ≈
              ContACT._spectral_radius(eliminate_groups(K, [2, 3])) rtol = 1e-14
        @test type_reproduction_number(cm3, [3, 1]; transmissibility=0.5) ≈
              ContACT._spectral_radius(eliminate_groups(K, [2])) rtol = 1e-14
    end
end

# Reducing a next-generation matrix along an injection of groups (`reduce_onto`), with
# the injection as a Catlab `FinFunction` that records which group of `K` each group of
# the result is.
@testset "reduce_onto: identity, composition along FinFunctions, and guards" begin
    using Random
    attempt(f) = try
        f()
    catch err
        err isa ArgumentError || rethrow()
        nothing
    end

    @testset "kept_inclusion reproduces eliminate_groups exactly" begin
        @test collect(kept_inclusion(5, [4, 2])) == [1, 3, 5]
        @test length(codom(kept_inclusion(5, [4, 2]))) == 5
        rng = Random.MersenneTwister(11)
        disagreements = 0
        for _ in 1:500
            n = rand(rng, 2:6)
            K = rand(rng, n, n) .* (1.2 * rand(rng))
            groups = Random.randperm(rng, n)[1:rand(rng, 0:n)]
            a = attempt(() -> eliminate_groups(K, groups))
            b = attempt(() -> reduce_onto(K, kept_inclusion(n, groups)))
            disagreements += (a === nothing) != (b === nothing) ||
                             (a !== nothing && a != b)
        end
        @test disagreements == 0
    end

    @testset "the identity and bijections only relabel" begin
        K = [0.2 0.5 0.0; 0.1 0.3 0.4; 0.0 0.6 0.1]
        H = reduce_onto(K, FinFunction([1, 2, 3], 3))
        @test H == K
        H[1, 1] = 9.0
        @test K[1, 1] == 0.2
        σ = [3, 1, 2]
        @test reduce_onto(K, FinFunction(σ, 3)) == K[σ, σ]
    end

    @testset "the order of the result's groups is set by ι" begin
        K = [0.2 0.5 0.1 0.0; 0.1 0.3 0.4 0.2; 0.3 0.6 0.1 0.0; 0.0 0.2 0.3 0.4]
        # Groups 4 and 1 of K, in that order; groups 2 and 3 are eliminated.
        @test reduce_onto(K, FinFunction([4, 1], 4)) ≈
              eliminate_groups(K, [2, 3])[[2, 1], [2, 1]] rtol = 1e-14
    end

    @testset "reducing along ι then κ equals reducing along ι ∘ κ, on the same domain" begin
        rng = Random.MersenneTwister(2027)
        n_defined = 0
        n_undefined = 0
        n_unordered = 0
        domain_disagreements = 0
        max_relative_error = 0.0
        for _ in 1:2000
            n = rand(rng, 3:7)
            K = rand(rng, n, n) .* (rand(rng, n, n) .< 0.7) .* (1.5 * rand(rng))
            k = rand(rng, 1:n-1)
            ι = FinFunction(Random.randperm(rng, n)[1:k], n)
            κ = FinFunction(Random.randperm(rng, k)[1:rand(rng, 0:k-1)], k)
            composite = compose[SkelFinSet()](κ, ι)
            @assert composite isa FinFunction && collect(composite) == collect(ι)[collect(κ)]
            n_unordered += !issorted(collect(ι)) || !issorted(collect(κ))
            joint = attempt(() -> reduce_onto(K, composite))
            stepwise = attempt(() -> reduce_onto(reduce_onto(K, ι), κ))
            if (joint === nothing) != (stepwise === nothing)
                domain_disagreements += 1
            elseif joint === nothing
                n_undefined += 1
            else
                n_defined += 1
                max_relative_error = max(max_relative_error,
                                         norm(stepwise - joint) / max(1.0, norm(joint)))
            end
        end
        @test domain_disagreements == 0
        @test max_relative_error < 1e-10
        # Most cases use injections that are not in increasing order, which the
        # integer interface cannot express.
        @test n_unordered > 1000
        @test n_defined > 200
        @test n_undefined > 200
    end

    @testset "invalid injections are rejected" begin
        K = [0.2 0.5 0.1; 0.1 0.3 0.4; 0.3 0.6 0.1]
        @test_throws ArgumentError reduce_onto(K, FinFunction([1, 1], 3))
        # Catlab accepts a FinFunction whose values leave its codomain.
        @test_throws ArgumentError reduce_onto(K, FinFunction([1, 4], 3))
        @test_throws ArgumentError reduce_onto(K, FinFunction([1, 2], 4))
        @test_throws ArgumentError reduce_onto([0.2 -0.5; 0.1 0.3], FinFunction([1], 2))
        @test_throws DimensionMismatch reduce_onto(K[1:2, :], FinFunction([1], 3))
        @test_throws ArgumentError reduce_onto([0.3 0.2; 0.1 1.0], FinFunction([1], 2))
        # Julia's own ∘ gives a ComposedFunction, which is not a FinFunction.
        @test_throws MethodError reduce_onto(K, FinFunction([1, 3], 3) ∘ FinFunction([2], 2))
        @test_throws ArgumentError kept_inclusion(3, [1, 1])
        @test_throws ArgumentError kept_inclusion(3, [4])
    end
end

# ─────────────────────────────────────────────────────────────────────────────
# Unit semantics as a groupoid of representations, and naturality of the
# operations defined on it. Formalised in proofs/ContACTProofs/UnitSemantics.lean
# (`rescale_one`/`rescale_rescale`/`rescale_inv`, `symmetrise_naturality`,
# `symmetriseAt_counts`, `symmetriseAt_perCapita`,
# `symmetrise_not_natural_naive`).
# ─────────────────────────────────────────────────────────────────────────────
@testset "Unit semantics" begin
    p = AgePartition([0, 18, 65])
    # Deliberately unequal populations: every failure mode here is invisible
    # when all N_j agree.
    N = [1000.0, 3000.0, 500.0]
    M = [2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5]
    cm = ContactMatrix(M, p, N)

    reps = (MeanContacts(), ContactCounts(), PerCapitaRate())

    # Exponent the reciprocity law actually sees: e = b - a.
    recip_exp(s) = population_exponents(s)[2] - population_exponents(s)[1]

    @testset "representations form a groupoid" begin
        # Exponents (a,b) on total contacts: R[i,j] = T[i,j]*N_i^-a*N_j^-b.
        # Admissible representations are corners of the unit square, since a
        # contact involves one participant and one contactee.
        @test population_exponents(ContactCounts()) == (0, 0)
        @test population_exponents(MeanContacts()) == (0, 1)
        @test population_exponents(PerCapitaRate()) == (1, 1)
        for s in reps
            a, b = population_exponents(s)
            @test a in (0, 1) && b in (0, 1)
        end

        for s in reps
            cs = reinterpret_units(cm, s)
            @test cs.semantics isa typeof(s)
            # Identity: converting to the representation already held.
            @test matrix(reinterpret_units(cs, s)) ≈ matrix(cs)
            # Inverse.
            @test matrix(reinterpret_units(cs, MeanContacts())) ≈ M
            # Composition: any route between two representations agrees.
            for t in reps, u in reps
                direct = reinterpret_units(cs, u)
                viaT = reinterpret_units(reinterpret_units(cs, t), u)
                @test matrix(direct) ≈ matrix(viaT)
            end
        end
    end

    @testset "reciprocity is representation-dependent" begin
        # The general form is R[i,j]*N_j^e == R[j,i]*N_i^e, with e = b - a: the
        # reciprocity law sees only the difference of the two exponents.
        cm_sym = symmetrise(cm)
        for s in reps
            R = matrix(reinterpret_units(cm_sym, s))
            e = recip_exp(s)
            for i in 1:3, j in 1:3
                @test R[i, j] * N[j]^e ≈ R[j, i] * N[i]^e
            end
        end

        C = matrix(to_counts(cm_sym))
        P = matrix(to_per_capita(cm_sym))
        S = matrix(cm_sym)
        for i in 1:3, j in 1:3
            @test S[i, j] * N[j] ≈ S[j, i] * N[i]   # MeanContacts: e = 1
            @test C[i, j] ≈ C[j, i]                 # ContactCounts: e = 0
            @test P[i, j] ≈ P[j, i]                 # PerCapitaRate: e = 0
        end
        # The property PerCapitaRate is named for: a reciprocal matrix is
        # symmetric in this representation. This is Lomas et al.'s β_ij.
        @test P ≈ transpose(P)
    end

    @testset "symmetrise: naturality square" begin
        # reinterpret_units ∘ symmetrise == symmetrise ∘ reinterpret_units,
        # for every pair of representations.
        for s in reps, t in reps
            cs = reinterpret_units(cm, s)
            convert_then_sym = symmetrise(reinterpret_units(cs, t))
            sym_then_convert = reinterpret_units(symmetrise(cs), t)
            @test matrix(convert_then_sym) ≈ matrix(sym_then_convert)
            @test typeof(convert_then_sym.semantics) == typeof(sym_then_convert.semantics)
        end
    end

    @testset "symmetrise: closed form per representation" begin
        # e = 0: plain averaging, no population in the formula.
        C = matrix(to_counts(cm))
        @test matrix(symmetrise(to_counts(cm))) ≈ (C .+ transpose(C)) ./ 2

        P = matrix(to_per_capita(cm))
        @test matrix(symmetrise(to_per_capita(cm))) ≈ (P .+ transpose(P)) ./ 2

        # e = 1: the familiar MeanContacts formula.
        @test matrix(symmetrise(cm)) ≈
            [(M[i, j] * N[j] + M[j, i] * N[i]) / (2 * N[j]) for i in 1:3, j in 1:3]

        # Two representations can share a formula (both e = 0) and still be
        # different objects.
        @test recip_exp(ContactCounts()) == recip_exp(PerCapitaRate()) == 0
        @test !(C ≈ P)
    end

    @testset "PerCapitaRate agrees with the activity lift's β" begin
        # Lomas et al. (2025): β_ij = a_i·a_j/D. ContACT's reciprocal lift is
        # M[i,j] = a_i·N_i·a_j/D, so β is exactly the PerCapitaRate view of it.
        act = [0.8, 1.3, 0.5]
        D = sum(act .* N)
        M_lift = [act[i] * N[i] * act[j] / D for i in 1:3, j in 1:3]
        cm_lift = ContactMatrix(M_lift, p, N)
        β = [act[i] * act[j] / D for i in 1:3, j in 1:3]

        @test matrix(to_per_capita(cm_lift)) ≈ β
        @test β ≈ transpose(β)
        # The lift is already reciprocal, so symmetrisation is a no-op there.
        @test matrix(symmetrise(to_per_capita(cm_lift))) ≈ β
    end

    @testset "symmetrise: idempotent in every representation" begin
        for s in reps
            cs = reinterpret_units(cm, s)
            @test matrix(symmetrise(symmetrise(cs))) ≈ matrix(symmetrise(cs))
        end
    end

    @testset "the naive non-dispatching formula breaks naturality" begin
        # Regression guard: applying the MeanContacts formula to a ContactCounts
        # matrix is what `symmetrise` used to do. It is a different matrix, so a
        # future refactor that drops the dispatch will fail here rather than
        # silently return a mislabelled result.
        C = matrix(to_counts(cm))
        naive = [(C[i, j] * N[j] + C[j, i] * N[i]) / (2 * N[j]) for i in 1:3, j in 1:3]
        correct = matrix(symmetrise(to_counts(cm)))
        @test !(naive ≈ correct)
        # And the naive result is not even reciprocal in the counts sense.
        @test !(naive ≈ transpose(naive))
    end

    @testset "zero populations" begin
        p2 = AgePartition([0, 18])

        # Guards are per-direction, because the conversions rescale different
        # axes. `to_counts` scales columns; `to_per_capita` scales rows.
        bad_col = ContactMatrix([0.0 1.0; 0.0 0.0], p2, [10.0, 0.0])
        @test_throws ArgumentError to_counts(bad_col)
        @test matrix(to_per_capita(bad_col)) ≈ [0.0 0.1; 0.0 0.0]  # rows are fine

        bad_row = ContactMatrix([0.0 0.0; 1.0 0.0], p2, [10.0, 0.0])
        @test_throws ArgumentError to_per_capita(bad_row)
        @test matrix(to_counts(bad_row)) ≈ [0.0 0.0; 10.0 0.0]     # columns are fine

        # `symmetrise` is *more* permissive than conversion, and deliberately
        # so: its guard is on total contacts `M[i,j]·N_j`, which vanish for
        # `bad_col`, whereas conversion needs the raw entry to vanish to stay
        # invertible. So the naturality square above is stated on the
        # conversions' domain, which is the smaller of the two.
        @test matrix(symmetrise(bad_col)) ≈ zeros(2, 2)
        # A nonzero *total* against an empty group is inconsistent for both.
        @test_throws ArgumentError symmetrise(bad_row)

        # An empty group with no contacts is fine in every representation.
        ok = ContactMatrix([1.0 0.0; 0.0 0.0], p2, [10.0, 0.0])
        for s in reps
            os = reinterpret_units(ok, s)
            @test matrix(reinterpret_units(os, MeanContacts())) ≈ matrix(ok)
            @test matrix(symmetrise(os)) ≈ matrix(symmetrise(os))
        end
        # ContactCounts symmetrisation needs no division, so it goes through.
        @test matrix(symmetrise(to_counts(ok))) ≈ [10.0 0.0; 0.0 0.0]
    end
end

# Every structural morphism commutes with the unit-semantics isomorphisms:
#     reinterpret_units(op(cm), s) == op(reinterpret_units(cm, s))
# Any new morphism belongs in this testset.
@testset "Naturality of unit semantics" begin
    fine = AgePartition([0, 18, 65])
    coarse = AgePartition([0, 18])
    N = [1000.0, 3000.0, 500.0]
    M = [2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5]
    cm = ↔(ContactMatrix(M, fine, N))
    cmc = coarsen(cm, coarse)
    cm2 = ↔(ContactMatrix(M .* 0.5, fine, N))
    coupling = [0.7 0.3; 0.3 0.7]

    reps = (MeanContacts(), ContactCounts(), PerCapitaRate())

    Nreproj = [800.0, 1200.0, 900.0]

    morphisms = (
        ("symmetrise (↔)", c -> symmetrise(c),                cm),
        ("coarsen (↓)",    c -> coarsen(c, coarse),           cm),
        ("refine (↑)",     c -> refine(c, fine, N),           cmc),
        ("stratify (⊗)",   c -> stratify(c, coupling),        cm),
        ("stratify_coarsen (⊗ then ↓)",
                           c -> stratify_coarsen(c, coupling, PartitionMap(stratified_partition(fine, 2), fine)), cm),
        ("reproject",      c -> reproject(c, Nreproj),        cm),
        ("transport_population", c -> transport_population(c, Nreproj), cm),
    )

    for (name, op, obj) in morphisms
        @testset "$name commutes with reinterpret_units" begin
            for s in reps
                lhs = op(reinterpret_units(obj, s))
                rhs = reinterpret_units(op(obj), s)
                @test matrix(lhs) ≈ matrix(rhs)
                @test typeof(lhs.semantics) == typeof(rhs.semantics)
                @test population(lhs) ≈ population(rhs)
                @test group_labels(lhs) == group_labels(rhs)
            end
        end
    end

    @testset "compose (⊕) commutes with reinterpret_units" begin
        for s in reps
            lhs = compose_matrices(reinterpret_units(cm, s), reinterpret_units(cm2, s))
            rhs = reinterpret_units(compose_matrices(cm, cm2), s)
            @test matrix(lhs) ≈ matrix(rhs)
            @test typeof(lhs.semantics) == typeof(rhs.semantics)
        end
    end

    # Open composition is ⊕'s partial-overlap generalisation, and is natural for
    # the same reason: the representation isos are diagonal and linear, so they
    # pass through a sum of entries. Glued populations agree by construction —
    # the pushout rejects the composite otherwise — so no conversion sees a
    # population it disagrees about.
    @testset "open composition commutes with reinterpret_units" begin
        overlap = @relation (child, adult, elder) begin
            home(child, adult)
            work(adult, elder)
        end
        home = ↔(ContactMatrix([5.0 2.0; 4.0 4.5],
                               CategoricalPartition(:group, ["child", "adult"]),
                               [100.0, 200.0]))
        work = ↔(ContactMatrix([5.0 6.0; 1.5 2.0],
                               CategoricalPartition(:group, ["adult", "elder"]),
                               [200.0, 50.0]))
        glue(h, w, s) = ContactMatrix(
            oapply(overlap, [OpenContactMatrix(h, "child", "adult"),
                             OpenContactMatrix(w, "adult", "elder")]), s)

        for s in reps
            lhs = glue(reinterpret_units(home, s), reinterpret_units(work, s), s)
            rhs = reinterpret_units(glue(home, work, MeanContacts()), s)
            @test matrix(lhs) ≈ matrix(rhs) atol=1e-10
            @test typeof(lhs.semantics) == typeof(rhs.semantics)
            @test population(lhs) ≈ population(rhs)
        end
    end

    @testset "heterogeneous stratify (⊗) commutes" begin
        for s in reps
            cs = [reinterpret_units(cm, s), reinterpret_units(cm2, s)]
            lhs = stratify(cs, coupling)
            rhs = reinterpret_units(stratify([cm, cm2], coupling), s)
            @test matrix(lhs) ≈ matrix(rhs)
            @test typeof(lhs.semantics) == typeof(rhs.semantics)
        end
    end

    @testset "heterogeneous stratify_coarsen (⊗ then ↓) commutes" begin
        f = PartitionMap(stratified_partition(fine, 2), fine)
        for s in reps
            cs = [reinterpret_units(cm, s), reinterpret_units(cm2, s)]
            lhs = stratify_coarsen(cs, coupling, f)
            rhs = reinterpret_units(stratify_coarsen([cm, cm2], coupling, f), s)
            @test matrix(lhs) ≈ matrix(rhs)
            @test typeof(lhs.semantics) == typeof(rhs.semantics)
            @test population(lhs) ≈ population(rhs)
        end
    end

    @testset "transport is the identity in the home representation" begin
        # ↔ and ↓ are both written in MeanContacts, and cm is MeanContacts, so _via
        # routes straight to the home implementation. These pin that routing: a wrong
        # home tag, or a formula belonging to another representation, changes the
        # numbers outright. == rather than ≈ holds the arithmetic itself fixed —
        # rewriting a morphism in another representation reassociates it.
        # (_via's short-circuit is not what this pins: reinterpret_units returns early
        # on an identity conversion, so the long path is the same numbers on the same
        # domain, two intermediate wrappers more.)
        @test matrix(symmetrise(cm)) == matrix(ContACT._symmetrise_mean(cm))
        @test matrix(coarsen(cm, coarse)) ==
              matrix(ContACT._coarsen_mean(cm, PartitionMap(fine, coarse)))
        @test matrix(reproject(cm, Nreproj)) ==
              matrix(ContACT._reproject_mean(cm, Nreproj))
    end

    @testset "morphisms compose across representations" begin
        pipeline(c) = symmetrise(refine(coarsen(c, coarse), fine, N))
        for s in reps
            @test matrix(pipeline(reinterpret_units(cm, s))) ≈
                  matrix(reinterpret_units(pipeline(cm), s))
        end
    end
end

# Scalars leave the category, so transport does not apply to them. Each must
# either agree across representations or reject the ones it is not defined on.
@testset "Representation-dependent scalars" begin
    p = AgePartition([0, 18, 65])
    N = [1000.0, 3000.0, 500.0]
    M = [2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5]
    cm = ↔(ContactMatrix(M, p, N))

    @testset "assortativity_index requires MeanContacts" begin
        @test assortativity_index(cm) > 0
        @test_throws ArgumentError assortativity_index(to_counts(cm))
        @test_throws ArgumentError assortativity_index(to_per_capita(cm))
        # Guarded because it is not invariant: the counts reading differs.
        Mc = matrix(to_counts(cm))
        @test sum(Mc[i, i] / sum(Mc[i, :]) for i in 1:3) ≉ assortativity_index(cm)
    end

    @testset "next-generation quantities require MeanContacts" begin
        for f in (next_generation_matrix, basic_reproduction_number, R0, R₀)
            @test_throws ArgumentError f(to_counts(cm))
            @test_throws ArgumentError f(to_per_capita(cm))
        end
        @test_throws ArgumentError r0_bounds(to_counts(cm))
        @test_throws ArgumentError calibrate_transmissibility(to_per_capita(cm), 2.0)
    end

    @testset "spectral_radius is raw and representation-dependent" begin
        @test spectral_radius(cm) ≈ R0(cm)
        @test spectral_radius(to_counts(cm)) ≉ spectral_radius(cm)
        @test spectral_radius(to_per_capita(cm)) ≉ spectral_radius(cm)
    end
end

@testset "ACSet schemas" begin
    @testset "ContactSurveyACSet" begin
        survey = make_test_survey()
        partition = AgePartition([0, 18, 65])
        acs = ContactSurveyACSet(survey, partition)

        @test nparts(acs, :G) == 3
        @test nparts(acs, :P) == 10
        @test nparts(acs, :C) == 20

        # Every contact links to a participant
        for k in 1:nparts(acs, :C)
            reporter_idx = subpart(acs, k, :reporter)
            @test 1 <= reporter_idx <= nparts(acs, :P)
        end

        invalid_age = ContactSurvey(
            DataFrame(part_id=[1], part_age=[-1.0]),
            DataFrame(part_id=[1], cnt_age=[10.0]),
        )
        @test_throws ArgumentError ContactSurveyACSet(invalid_age, partition)

        # Survey with contacts referencing unknown participants is rejected at construction
        @test_throws ArgumentError ContactSurvey(
            DataFrame(part_id=[1], part_age=[10.0]),
            DataFrame(part_id=[2], cnt_age=[10.0]),
        )
    end

    @testset "LabelledContactMatrix ACSet" begin
        p = AgePartition([0, 18, 65])
        pop = [1000.0, 3000.0, 500.0]
        M = [2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5]
        cm = ContactMatrix(M, p, pop)

        acs = LabelledContactMatrix(cm)
        @test nparts(acs, :G) == 3
        @test nparts(acs, :E) == 9  # 3×3 entries
        @test subpart(acs, 1, :gname) == "[0,18)"
    end

    @testset "migrate_coarsen (functorial data migration)" begin
        survey = make_test_survey()
        fine = AgePartition([0, 18, 45, 65])
        acs_fine = ContactSurveyACSet(survey, fine)

        coarse = AgePartition([0, 45])
        f = AgeMap(fine, coarse)
        acs_coarse = migrate_coarsen(acs_fine, f)

        @test nparts(acs_coarse, :G) == 2
        @test nparts(acs_coarse, :P) == nparts(acs_fine, :P)
        @test nparts(acs_coarse, :C) == nparts(acs_fine, :C)
    end

    @testset "ContactSharer & UWD composition" begin
        M_home = [2.0 0.5; 0.5 1.5]
        M_work = [0.0 0.0; 0.0 2.0]

        diagram = @relation (age,) begin
            home(age)
            work(age)
        end

        sharers = Dict(
            :home => ContactSharer(M_home),
            :work => ContactSharer(M_work)
        )

        result = compose_uwd(diagram, sharers)
        @test result ≈ M_home + M_work
    end

    # Open matrices compose by pushout over their shared groups. Only G is
    # exposed, so entries are unioned rather than added; the addition happens in
    # the reduction back to a ContactMatrix. Both parts below are reciprocal on
    # their own group set, built from a symmetric total-contact matrix.
    @testset "Open contact matrices" begin
        pop_home, pop_work = [100.0, 200.0], [200.0, 50.0]
        # T_home = [500 400; 400 900], T_work = [1000 300; 300 100], divided by N_j.
        M_home = [5.0 2.0; 4.0 4.5]
        M_work = [5.0 6.0; 1.5 2.0]
        home = ContactMatrix(M_home, CategoricalPartition(:group, ["child", "adult"]), pop_home)
        work = ContactMatrix(M_work, CategoricalPartition(:group, ["adult", "elder"]), pop_work)

        counts(cm) = matrix(cm) * Diagonal(population(cm))

        # "adult" is exposed by both boxes, so the two matrices are glued there.
        overlap = @relation (child, adult, elder) begin
            home(child, adult)
            work(adult, elder)
        end
        composite = oapply(overlap, [OpenContactMatrix(home, "child", "adult"),
                                     OpenContactMatrix(work, "adult", "elder")])

        @testset "pushout unions entries; reduction sums them" begin
            @test nparts(apex(composite), :G) == 3
            @test nparts(apex(composite), :E) == 8   # 4 + 4, nothing identified

            total = ContactMatrix(composite, MeanContacts())
            @test group_labels(total) == ["child", "adult", "elder"]
            @test population(total) == [100.0, 200.0, 50.0]
            # adult–adult is the only pair both parts contribute to: 4.5 + 5.0.
            # child–elder is in neither part, so the parts interact only through
            # the shared boundary.
            @test matrix(total) ≈ [5.0 2.0 0.0
                                   4.0 9.5 6.0
                                   0.0 1.5 2.0] atol=1e-10
            @test total.semantics isa MeanContacts
        end

        @testset "total contacts are additive" begin
            total = ContactMatrix(composite, MeanContacts())
            @test sum(counts(total)) ≈ sum(counts(home)) + sum(counts(work))
        end

        @testset "reciprocity preserved" begin
            C = counts(ContactMatrix(composite, MeanContacts()))
            @test C ≈ transpose(C) atol=1e-10
        end

        @testset "full overlap agrees with ⊕" begin
            # Same partition on both boxes, every group exposed: the pushout
            # degenerates to the elementwise sum, so it must reproduce ⊕ exactly.
            age = AgePartition([0, 18, 65])
            pop = [1000.0, 3000.0, 500.0]
            a = ↔(ContactMatrix([2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5], age, pop))
            b = ↔(ContactMatrix([0.5 0.2 0.1; 0.2 1.0 0.3; 0.1 0.3 0.4], age, pop))

            shared = @relation (g1, g2, g3) begin
                first(g1, g2, g3)
                second(g1, g2, g3)
            end
            glued = oapply(shared, [OpenContactMatrix(a), OpenContactMatrix(b)])
            reduced = ContactMatrix(glued, MeanContacts())

            @test matrix(reduced) ≈ matrix(a ⊕ b) atol=1e-10
            @test population(reduced) ≈ population(a ⊕ b)
            @test group_labels(reduced) == group_labels(a ⊕ b)
        end

        @testset "glued groups must agree on population and label" begin
            wrong_pop = ContactMatrix(M_work, CategoricalPartition(:group, ["adult", "elder"]),
                                      [999.0, 50.0])
            @test_throws ErrorException oapply(
                overlap, [OpenContactMatrix(home, "child", "adult"),
                          OpenContactMatrix(wrong_pop, "adult", "elder")])

            # Exposed by index, so the leg resolves and the mismatch is caught by
            # the colimit rather than by label lookup.
            wrong_label = ContactMatrix(M_work, CategoricalPartition(:group, ["ADULT", "elder"]),
                                        pop_work)
            @test_throws ErrorException oapply(
                overlap, [OpenContactMatrix(home, "child", "adult"),
                          OpenContactMatrix(wrong_label, 1, 2)])
        end

        @testset "unglued duplicate labels are rejected on reduction" begin
            # Same two matrices, but "adult" left unexposed on both sides: the
            # colimit copies it instead of gluing, which is not a partition.
            disjoint = @relation (a, b, c, d) begin
                home(a, b)
                work(c, d)
            end
            copied = oapply(disjoint, [OpenContactMatrix(home, "child", "adult"),
                                       OpenContactMatrix(work, "adult", "elder")])
            @test_throws ArgumentError ContactMatrix(copied, MeanContacts())
        end

        @testset "leg specification" begin
            # Labels and indices name the same groups.
            @test legs(OpenContactMatrix(home, "child", "adult")) ==
                  legs(OpenContactMatrix(home, 1, 2))
            # No legs: every group exposed on its own, as in AlgebraicPetri.
            @test length(legs(OpenContactMatrix(home))) == n_groups(home)
            @test ContACT.Open === OpenContactMatrix

            @test_throws ArgumentError OpenContactMatrix(home, "teenager")
            @test_throws ArgumentError OpenContactMatrix(home, 3)
        end

        @testset "number types" begin
            exact_home = ContactMatrix(Rational{Int}[5 2; 4 9//2],
                                       CategoricalPartition(:group, ["child", "adult"]), [100, 200])
            exact_work = ContactMatrix(Rational{Int}[5 6; 3//2 2],
                                       CategoricalPartition(:group, ["adult", "elder"]), [200, 50])
            glue(h, w) = ContactMatrix(oapply(overlap, [OpenContactMatrix(h, "child", "adult"),
                                                        OpenContactMatrix(w, "adult", "elder")]),
                                       MeanContacts())
            @test eltype(matrix(ContactMatrix(composite, MeanContacts()))) == Float64
            exact = glue(exact_home, exact_work)
            @test eltype(matrix(exact)) == Rational{Int}
            @test matrix(exact) == Rational{Int}[5 2 0; 4 19//2 6; 0 3//2 2]
            # Boxes of different number types glue, and the composite has their
            # promoted type.
            mixed = glue(exact_home, work)
            @test eltype(matrix(mixed)) == Float64
            @test matrix(mixed) == matrix(ContactMatrix(composite, MeanContacts()))
        end

        @testset "ACSet round trip" begin
            back = ContactMatrix(LabelledContactMatrix(home), MeanContacts())
            @test matrix(back) == matrix(home)
            @test population(back) == population(home)
            @test group_labels(back) == group_labels(home)
            # The schema carries no unit tag, so it cannot be defaulted.
            @test_throws MethodError ContactMatrix(LabelledContactMatrix(home))

            # The schema stores labels, not partitions, so an age partition comes
            # back as a categorical one over the same labels.
            aged = ContactMatrix([2.0 1.0; 1.0 3.0], AgePartition([0, 18]), [100.0, 200.0])
            aged_back = ContactMatrix(LabelledContactMatrix(aged), MeanContacts())
            @test matrix(aged_back) == matrix(aged)
            @test group_labels(aged_back) == group_labels(aged)
            @test aged_back.partition isa CategoricalPartition
            @test_throws ArgumentError aged ⊕ aged_back
        end
    end
end

@testset "Extended operators" begin
    @testset "ρ (spectral radius)" begin
        p = AgePartition([0, 18, 65])
        M = [2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5]
        pop = [1000.0, 3000.0, 500.0]
        cm = ContactMatrix(M, p, pop)
        @test ρ(cm) == spectral_radius(cm)
        @test ρ(cm) > 0
    end

    @testset "↓ with AgeMap" begin
        fine = AgePartition([0, 5, 18, 65])
        M = [4.0 1.0 0.5 0.2; 1.0 3.0 1.0 0.3; 0.5 1.0 2.5 0.8; 0.2 0.3 0.8 1.5]
        pop = [500.0, 1000.0, 3000.0, 800.0]
        cm = ContactMatrix(M, fine, pop)
        coarse = AgePartition([0, 18])
        f = AgeMap(fine, coarse)
        # Operator with AgeMap should equal function call
        @test matrix(cm ↓ f) ≈ matrix(coarsen(cm, f))
        @test matrix(cm ↓ f) ≈ matrix(cm ↓ coarse)
    end

    @testset "↑ with RefinementPrior" begin
        coarse = AgePartition([0, 18, 65])
        M = [2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5]
        pop_coarse = [2000.0, 4000.0, 1000.0]
        cm = ContactMatrix(M, coarse, pop_coarse)

        fine = AgePartition([0, 5, 18, 45, 65])
        fine_pop = [800.0, 1200.0, 2000.0, 2000.0, 1000.0]
        prior = RefinementPrior(fine, fine_pop)

        cm_fine = cm ↑ prior
        @test n_groups(cm_fine) == 5
        @test population(cm_fine) == fine_pop
        @test matrix(cm_fine) ≈ matrix(refine(cm, fine, fine_pop))

        # ↑ is a section of ↓, so coarsening back along the same map returns cm
        @test matrix((cm ↑ prior) ↓ PartitionMap(fine, coarse)) ≈ M

        # Dimension mismatch in RefinementPrior
        @test_throws DimensionMismatch RefinementPrior(fine, [1.0, 2.0])
        @test_throws ArgumentError RefinementPrior(fine, [800.0, -1.0, 2000.0, 2000.0, 1000.0])
    end

    @testset "⤊ with ActivityRefinement" begin
        participants = DataFrame(part_id=1:2, part_age=[10.0, 10.0], score=[1.0, 3.0])
        contacts = DataFrame(part_id=[1, 2, 2], cnt_age=[10.0, 10.0, 10.0])
        survey = ContactSurvey(participants, contacts)
        cm = ↔(survey ▷ AgePartition([0]))
        spec = ActivityRefinement(survey; n=2, score_col=:score)
        @test matrix(cm ⤊ spec) ≈ matrix(activity_refine(cm, spec))
    end

    @testset "▷ (matrix construction)" begin
        survey = make_test_survey()
        partition = AgePartition([0, 18, 65])
        # Operator should equal function call
        cm_op = survey ▷ partition
        cm_fn = compute_matrix(survey, partition)
        @test matrix(cm_op) ≈ matrix(cm_fn)
        @test n_groups(cm_op) == 3
    end

    @testset "∘ (AgeMap composition)" begin
        fine = AgePartition([0, 5, 18, 45, 65])
        medium = AgePartition([0, 18, 65])
        coarse = AgePartition([0, 65])

        f = AgeMap(fine, medium)   # fine → medium
        g = AgeMap(medium, coarse) # medium → coarse
        h = g ∘ f                  # fine → coarse

        @test h.domain.limits == fine.limits
        @test h.codomain.limits == coarse.limits

        # Functoriality: matrix(coarsen(cm, g ∘ f)) ≈ matrix(coarsen(coarsen(cm, f), g))
        M = [4.0 1.0 0.5 0.2 0.1;
             1.0 3.0 1.0 0.3 0.1;
             0.5 1.0 2.5 0.8 0.2;
             0.2 0.3 0.8 1.5 0.4;
             0.1 0.1 0.2 0.4 1.0]
        pop = [500.0, 1000.0, 2000.0, 1500.0, 800.0]
        cm = ContactMatrix(M, fine, pop)

        lhs = cm ↓ h
        rhs = (cm ↓ f) ↓ g
        @test matrix(lhs) ≈ matrix(rhs)

        # Incompatible composition should throw
        wrong = AgeMap(AgePartition([0, 30, 65]), coarse)
        @test_throws ArgumentError wrong ∘ f
    end
end

@testset "Integrated algebraic pipeline" begin
    survey = make_test_survey()
    fine = AgePartition([0, 18, 45, 65])
    medium = AgePartition([0, 18, 65])
    coarse = AgePartition([0, 65])
    coupling = [0.8 0.2; 0.1 0.9]

    f = AgeMap(fine, medium)
    g = AgeMap(medium, coarse)
    h = g ∘ f

    cm_fine = survey ▷ fine
    cm_medium = cm_fine ↓ f
    cm_coarse = cm_fine ↓ h
    cm_two_step = cm_medium ↓ g
    @test matrix(cm_coarse) ≈ matrix(cm_two_step)

    reciprocal = ↔(cm_medium)
    N = population(reciprocal)
    R = matrix(reciprocal)
    @test all(R[i, j] * N[j] ≈ R[j, i] * N[i] for i in 1:n_groups(reciprocal), j in 1:n_groups(reciprocal))

    regional = reciprocal ⊗ coupling
    @test n_groups(regional) == 2 * n_groups(reciprocal)
    @test ρ(regional) > 0

    intervention = reciprocal ⊕ ContactMatrix(zeros(n_groups(reciprocal), n_groups(reciprocal)),
                                               reciprocal.partition,
                                               population(reciprocal))
    @test matrix(intervention) ≈ matrix(reciprocal)
end

@testset "inferred interval maps cover the same range" begin
    # Accepted: the coarse limits are a subset of the fine ones and both start at the
    # same limit. The last interval has no upper end, so the fine groups above the last
    # coarse limit go to the last coarse group.
    @test collect(PartitionMap(AgePartition([0, 5, 18, 65]), AgePartition([0, 18])).mapping) ==
          [1, 1, 2, 2]
    @test collect(AgeMap(AgePartition([5, 18, 65]), AgePartition([5])).mapping) == [1, 1, 1]

    # Rejected: the coarse partition starts above the fine one, so the fine groups below
    # its first limit lie in no coarse interval.
    fine = AgePartition([0, 5, 18, 65])
    for coarse in (AgePartition([5, 18]), AgePartition([18, 65]), AgePartition([65]))
        err = try PartitionMap(fine, coarse); nothing catch e; e end
        @test err isa ArgumentError
        @test occursin("starts at", err.msg)
        @test_throws ArgumentError AgeMap(fine, coarse)
    end

    # Rejected as before: a coarse limit that cuts through a fine interval.
    @test_throws ArgumentError PartitionMap(AgePartition([0, 15, 20]), AgePartition([0, 18]))

    # ↓ onto a partition infers the map, so it rejects the same pairs.
    cm = ContactMatrix([2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5], AgePartition([0, 5, 18]),
                       [100.0, 300.0, 500.0])
    @test_throws ArgumentError cm ↓ AgePartition([5, 18])
    @test n_groups(cm ↓ AgePartition([0, 18])) == 2

    # An explicit map still merges the lowest fine groups into the first coarse group.
    explicit = cm ↓ PartitionMap(AgePartition([0, 5, 18]), AgePartition([5, 18]), [1, 1, 2])
    @test population(explicit) == [400.0, 500.0]
end

@testset "SEP metrics" begin
    # 2×2 product partition: age × SEP
    age = IntervalPartition{:age,Float64}([0.0, 50.0])
    sep = CategoricalPartition(:sep, ["low", "high"])
    prod_part = age × sep
    # 4 groups: (young,low), (young,high), (old,low), (old,high)
    pop = [300.0, 200.0, 250.0, 250.0]
    # Build a matrix with known structure:
    # - diagonal-heavy in SEP dimension (assortative by SEP)
    M = [4.0 1.0 1.0 0.5;   # (young,low) contacted by ...
         1.0 3.0 0.5 1.0;   # (young,high) contacted by ...
         1.0 0.5 4.0 1.0;   # (old,low) contacted by ...
         0.5 1.0 1.0 3.0]   # (old,high) contacted by ...
    cm = ContactMatrix(M, prod_part, pop)

    @testset "marginal_matrix" begin
        # Marginalize to SEP dimension
        cm_sep = marginal_matrix(cm, :sep)
        @test n_groups(cm_sep) == 2
        @test group_labels(cm_sep) == ["low", "high"]
        # Marginal should be 2×2 with age summed out
        @test all(matrix(cm_sep) .> 0)

        # Marginalize to age dimension
        cm_age = marginal_matrix(cm, :age)
        @test n_groups(cm_age) == 2
        @test group_labels(cm_age) == ["[0,50)", "50+"]
    end

    @testset "assortativity_index" begin
        # Purely proportionate mixing 2×2: assortativity = 1.0
        prop_M = [0.6 0.4; 0.6 0.4]  # row-normalized constant → diag/row sums to 1.0
        prop_cm = ContactMatrix(prop_M, sep, [500.0, 500.0])
        ai_prop = assortativity_index(prop_cm)
        @test ai_prop ≈ 1.0

        # Perfect assortative 2×2: assortativity = 2.0
        assort_M = [1.0 0.0; 0.0 1.0]
        assort_cm = ContactMatrix(assort_M, sep, [500.0, 500.0])
        ai_assort = assortativity_index(assort_cm)
        @test ai_assort ≈ 2.0

        # Anti-assortative 2×2: assortativity = 0.0
        anti_M = [0.0 1.0; 1.0 0.0]
        anti_cm = ContactMatrix(anti_M, sep, [500.0, 500.0])
        ai_anti = assortativity_index(anti_cm)
        @test ai_anti ≈ 0.0

        # Product matrix SEP-dimension assortativity
        ai_sep = assortativity_index(cm, :sep)
        @test ai_sep > 1.0  # our matrix is SEP-assortative
    end

    @testset "type_reproduction_number" begin
        # K = β·M, so the non-target block is K[2,2] = 2β and Tg is defined for β < 1/2,
        # where Tg = K11 + K12·K21/(1 - K22) = 2β + β²/(1 - 2β).
        simple_M = [2.0 1.0; 1.0 2.0]
        simple_pop = [500.0, 500.0]
        simple_cm = ContactMatrix(simple_M, sep, simple_pop)
        β = 0.25

        # Target group 1 only
        Tg = type_reproduction_number(simple_cm, [1]; transmissibility=β)
        @test Tg ≈ 2β + β^2 / (1 - 2β) rtol = 1e-12

        # Target all groups → should equal R0, with no condition on the other groups
        Tg_all = type_reproduction_number(simple_cm, [1, 2])
        R0_val = basic_reproduction_number(simple_cm)
        @test Tg_all ≈ R0_val

        # Boolean mask target
        Tg_bool = type_reproduction_number(simple_cm, [true, false]; transmissibility=β)
        @test Tg_bool ≈ Tg

        # Label-based target
        Tg_label = type_reproduction_number(simple_cm, ["low"]; transmissibility=β)
        @test Tg_label ≈ Tg
    end

    @testset "type_reproduction_number needs ρ(K_oo) < 1" begin
        simple_cm = ContactMatrix([2.0 1.0; 1.0 2.0], sep, [500.0, 500.0])
        # K[2,2] = 2β: at the boundary and beyond the non-target group sustains
        # transmission alone.
        @test_throws ArgumentError type_reproduction_number(simple_cm, [1]; transmissibility=0.5)
        @test_throws ArgumentError type_reproduction_number(simple_cm, [1]; transmissibility=1.0)
        @test_throws ArgumentError control_effort(simple_cm, [1]; transmissibility=1.0)

        # Every diagonal entry of K_oo = [0.5 0.8; 0.8 0.5] is below 1, but ρ(K_oo) = 1.3.
        g3 = CategoricalPartition(:g, ["a", "b", "c"])
        cm3 = ContactMatrix([1.0 0.1 0.1; 0.1 0.5 0.8; 0.1 0.8 0.5], g3, [1.0, 1.0, 1.0])
        @test_throws ArgumentError type_reproduction_number(cm3, [1])
        # Halving transmissibility gives ρ(K_oo) = 0.65; Tg is then defined and matches
        # the formula computed with an explicit inverse.
        K = next_generation_matrix(cm3; transmissibility=0.5)
        Tg_expected = maximum(abs.(eigvals(K[1:1, 1:1] + K[1:1, 2:3] * inv(I - K[2:3, 2:3]) * K[2:3, 1:1])))
        @test type_reproduction_number(cm3, [1]; transmissibility=0.5) ≈ Tg_expected rtol = 1e-12

        # A zero non-target block is allowed: infections pass through it once.
        cm0 = ContactMatrix([1.0 0.5 0.5; 0.5 0.0 0.0; 0.5 0.0 0.0], g3, [1.0, 1.0, 1.0])
        @test type_reproduction_number(cm0, [1]) ≈ 1.5 rtol = 1e-12
    end

    @testset "control_threshold" begin
        @test control_threshold(0.0) == 0.0
        @test control_threshold(1.0) == 0.0
        @test control_threshold(2.0) ≈ 0.5
        @test control_threshold(4.0) ≈ 0.75
        @test_throws ArgumentError control_threshold(-1.0)
        @test_throws ArgumentError control_threshold(Inf)
        # An integer input still gives a float, and the threshold is differentiable:
        # d/dTg (1 - 1/Tg) = 1/Tg² above Tg = 1, and 0 below it.
        @test control_threshold(2) === 0.5
        @test ForwardDiff.derivative(control_threshold, 2.0) ≈ 0.25 rtol = 1e-14
        @test ForwardDiff.derivative(control_threshold, 0.5) == 0.0
    end

    @testset "control_effort" begin
        simple_M = [2.0 1.0; 1.0 2.0]
        simple_pop = [600.0, 400.0]
        simple_cm = ContactMatrix(simple_M, sep, simple_pop)

        # Manual computation
        Tg = type_reproduction_number(simple_cm, [1]; transmissibility=0.25)
        thresh = control_threshold(Tg)
        effort = control_effort(simple_cm, [1], thresh)
        @test effort ≈ thresh * 600.0 / 1000.0
        @test effort >= 0

        # Keyword form should match
        effort_kw = control_effort(simple_cm, [1]; transmissibility=0.25)
        @test effort_kw ≈ effort
    end

    @testset "invalid target groups are rejected" begin
        simple_cm = ContactMatrix([2.0 1.0; 1.0 2.0], sep, [500.0, 500.0])

        @test_throws ArgumentError type_reproduction_number(simple_cm, Int[])            # empty collection
        @test_throws ArgumentError type_reproduction_number(simple_cm, [false, false])   # mask selects nothing
        @test_throws ArgumentError type_reproduction_number(simple_cm, [1, 1])           # duplicate index
        @test_throws ArgumentError type_reproduction_number(simple_cm, [3])              # index above n_groups
        @test_throws ArgumentError type_reproduction_number(simple_cm, [0])              # index below 1
        @test_throws ArgumentError type_reproduction_number(simple_cm, ["nonexistent"])  # label matches no group
        @test_throws ArgumentError type_reproduction_number(simple_cm, (1, 2))           # not index/label/mask
        @test_throws DimensionMismatch type_reproduction_number(simple_cm, [true, false, true])

        # control_effort routes through the same helper
        @test_throws ArgumentError control_effort(simple_cm, [3], 0.5)
        @test_throws DimensionMismatch control_effort(simple_cm, [true, false, true], 0.5)
    end

    @testset "PartitionMap product→product projection" begin
        # age × sep → sep projection
        proj = PartitionMap(prod_part, sep)
        cm_sep = coarsen(cm, proj)
        @test n_groups(cm_sep) == 2
        @test group_labels(cm_sep) == ["low", "high"]

        # Verify total contacts preserved
        C_full = matrix(cm) * Diagonal(pop)
        C_sep = matrix(cm_sep) * Diagonal(population(cm_sep))
        @test sum(C_full) ≈ sum(C_sep)

        # age × sep → age projection
        proj_age = PartitionMap(prod_part, age)
        cm_age = coarsen(cm, proj_age)
        @test n_groups(cm_age) == 2
        C_age = matrix(cm_age) * Diagonal(population(cm_age))
        @test sum(C_age) ≈ sum(C_full)
    end
end

@testset "Epidemic bounds" begin
    @testset "Scalar solvers" begin
        # Subcritical: t_α = 0 for α ≤ 1
        @test solve_final_size_scalar(0.5) == 0.0
        @test solve_final_size_scalar(1.0) == 0.0

        # Known values: α=2 → τ ≈ 0.7968
        τ2 = solve_final_size_scalar(2.0)
        @test abs(1 - τ2 - exp(-2.0 * τ2)) < 1e-12
        @test 0.79 < τ2 < 0.80

        # α=3 → τ ≈ 0.9401
        τ3 = solve_final_size_scalar(3.0)
        @test abs(1 - τ3 - exp(-3.0 * τ3)) < 1e-12
        @test 0.93 < τ3 < 0.95

        # Extended: γ=0 reduces to basic
        @test solve_final_size_ext(2.0, 0.0) ≈ τ2 atol=1e-10

        # Extended: γ > 0 always has positive solution
        t_ext = solve_final_size_ext(0.5, 1.0)
        @test t_ext > 0.0
        @test abs(t_ext - (1 - exp(-0.5 * t_ext - 1.0))) < 1e-12

        # Extended: larger γ → larger final size
        t1 = solve_final_size_ext(2.0, 0.5)
        t2 = solve_final_size_ext(2.0, 1.0)
        @test t2 > t1 > τ2
    end

    @testset "Vector final-size solver" begin
        # Homogeneous: K = [m], π = [1] → τ = t_m
        K1 = [2.5;;]
        π1 = [1.0]
        τ1 = solve_final_size_vector(K1, π1)
        @test length(τ1) == 1
        @test τ1[1] ≈ solve_final_size_scalar(2.5) atol=1e-10

        # Subcritical: R₀ ≤ 1
        K_sub = [0.4 0.2; 0.3 0.5]
        π_sub = [0.3, 0.7]
        @test all(solve_final_size_vector(K_sub, π_sub) .== 0.0)

        # 2-type symmetric: K = [a b; b a], π = [0.5, 0.5]
        K2 = [1.5 0.5; 0.5 1.5]
        π2 = [0.5, 0.5]
        τ2 = solve_final_size_vector(K2, π2)
        @test τ2[1] ≈ τ2[2] atol=1e-10  # symmetric → same final sizes
        @test all(τ2 .> 0)  # R₀ = 2 > 1
    end

    @testset "R₀ bounds - general" begin
        # Homogeneous: all row sums equal → bounds collapse
        K_homo = [1.0 1.0; 1.0 1.0]
        b = r0_bounds(K_homo; info=:row)
        @test b.lower ≈ 2.0
        @test b.upper ≈ 2.0

        # Asymmetric
        K_asym = [1.5 0.5; 0.3 1.7]
        b_row = r0_bounds(K_asym; info=:row)
        b_col = r0_bounds(K_asym; info=:col)
        R0_actual = maximum(abs.(eigvals(K_asym)))
        @test b_row.lower ≤ R0_actual ≤ b_row.upper
        @test b_col.lower ≤ R0_actual ≤ b_col.upper

        # Row sums: [2.0, 2.0] → bounds [2,2]
        @test b_row.lower ≈ 2.0
        @test b_row.upper ≈ 2.0

        # Both info
        b_both = r0_bounds(K_asym; info=:both)
        @test b_both.lower ≥ b_row.lower
        @test b_both.upper ≤ b_row.upper
    end

    @testset "R₀ bounds - detailed balance" begin
        # Symmetric K with equal π → detailed balance holds
        K_db = [2.0 0.5; 0.5 1.5]
        π_db = [0.5, 0.5]  # πᵢKᵢⱼ = πⱼKⱼᵢ ✓
        b = r0_bounds_detailed_balance(K_db, π_db; info=:row)
        R0_actual = maximum(abs.(eigvals(K_db)))

        # Lower bound ≥ general lower bound
        b_gen = r0_bounds(K_db; info=:row)
        @test b.lower ≥ b_gen.lower - 1e-10  # DB lower is tighter

        # Bounds contain actual R₀
        @test b.lower ≤ R0_actual + 1e-10
        @test b.upper ≥ R0_actual - 1e-10

        # ContactMatrix wrapper
        part = AgePartition([0, 50])
        cm = ContactMatrix([7.0 3.0; 3.0 5.0], part, [5000.0, 5000.0])
        b_cm = r0_bounds_detailed_balance(cm; info=:row)
        @test b_cm.lower > 0
        @test b_cm.upper ≥ b_cm.lower
    end

    @testset "Final size bounds - column sums" begin
        # 2-type example
        K = [1.8 0.4; 0.6 1.2]
        π = [0.3, 0.7]
        bounds = final_size_bounds(K, π; info=:col)

        # Actual final sizes for comparison
        τ_actual = solve_final_size_vector(K, π)

        # Bounds must contain actual values
        for i in 1:2
            @test bounds.lower[i] ≤ τ_actual[i] + 1e-8
            @test bounds.upper[i] ≥ τ_actual[i] - 1e-8
        end

        # Lower ≤ upper
        @test all(bounds.lower .≤ bounds.upper .+ 1e-10)
    end

    @testset "Final size bounds - row sums" begin
        K = [1.8 0.4; 0.6 1.2]
        π = [0.3, 0.7]
        bounds = final_size_bounds(K, π; info=:row)

        τ_actual = solve_final_size_vector(K, π)

        # Lower bounds are 0 (always valid)
        @test all(bounds.lower .== 0.0)

        # Upper bounds must contain actual
        for i in 1:2
            @test bounds.upper[i] ≥ τ_actual[i] - 1e-8
        end
    end

    @testset "Total final size bounds" begin
        K = [2.0 0.3; 0.5 1.5]
        π = [0.4, 0.6]
        τ_actual = solve_final_size_vector(K, π)
        τ_bar_actual = sum(π .* τ_actual)

        # Row sums
        b_row = total_final_size_bounds(K, π; info=:row)
        @test b_row.lower ≤ τ_bar_actual + 1e-8
        @test b_row.upper ≥ τ_bar_actual - 1e-8

        # Column sums
        b_col = total_final_size_bounds(K, π; info=:col)
        @test b_col.lower ≤ τ_bar_actual + 1e-8
        @test b_col.upper ≥ τ_bar_actual - 1e-8

        # Subcritical → all zero
        K_sub = [0.5 0.2; 0.1 0.4]
        b_sub = total_final_size_bounds(K_sub, π; info=:row)
        @test b_sub.lower == 0.0
        @test b_sub.upper == 0.0
    end

    @testset "info= argument validation" begin
        K = [1.5 0.5; 0.3 1.7]
        π = [0.5, 0.5]

        @test_throws ArgumentError r0_bounds(K; info=:bogus)
        @test_throws ArgumentError r0_bounds_detailed_balance(K, π; info=:bogus)
        @test_throws ArgumentError final_size_bounds(K, π; info=:bogus)
        @test_throws ArgumentError total_final_size_bounds(K, π; info=:bogus)

        # :both is valid for the R₀ bounds but NOT for the final-size bounds, whose
        # bodies are `if info == :col ... else <row>` — a widened guard would silently
        # return row bounds. This is the case that pins the two allowed sets apart.
        @test_throws ArgumentError final_size_bounds(K, π; info=:both)
        @test_throws ArgumentError total_final_size_bounds(K, π; info=:both)

        # The :both branch of the detailed-balance bounds. Intersecting the row and column
        # intervals is only meaningful when detailed balance actually holds — a precondition
        # the function does not check — so the pair is chosen to satisfy it exactly and the
        # property is asserted rather than assumed. Non-uniform π keeps the row and column
        # intervals distinct, so returning either one under :both fails here.
        K_db = [1.5 0.75; 0.25 1.25]
        π_db = [0.25, 0.75]
        @test π_db[1] * K_db[1, 2] == π_db[2] * K_db[2, 1]
        b_both = r0_bounds_detailed_balance(K_db, π_db; info=:both)
        @test b_both.lower ≤ b_both.upper
        @test b_both.lower ≤ maximum(abs.(eigvals(K_db))) ≤ b_both.upper
        @test b_both.lower > r0_bounds_detailed_balance(K_db, π_db; info=:row).lower
    end

    @testset "ContactMatrix convenience" begin
        part = AgePartition([0, 18, 65])
        pop = [11000.0, 33000.0, 9500.0]
        M = [7.0 2.5 1.0; 2.0 8.0 2.0; 0.5 2.0 4.0]
        cm = ContactMatrix(M, part, pop)

        b = r0_bounds(cm; info=:row)
        @test b.lower > 0
        @test b.upper ≥ b.lower

        fs = final_size_bounds(cm; info=:col)
        @test length(fs.lower) == 3
        @test all(fs.lower .≥ 0)
        @test all(fs.upper .≤ 1.0)

        tfs = total_final_size_bounds(cm; info=:row)
        @test 0 ≤ tfs.lower ≤ tfs.upper ≤ 1.0
    end

    @testset "Epidemic uncertainty over fiber" begin
        # Create a small set of contact matrices
        part = AgePartition([0, 50])
        pop = [5000.0, 5000.0]
        cms = [
            ContactMatrix([6.0 2.0; 2.0 5.0], part, pop),
            ContactMatrix([7.0 1.5; 1.5 4.5], part, pop),
            ContactMatrix([5.0 3.0; 3.0 6.0], part, pop),
        ]
        result = epidemic_uncertainty(cms)
        @test result.r0.lower ≤ result.r0.upper
        @test result.final_size.lower ≤ result.final_size.upper
        @test result.r0.lower > 0
        @test result.final_size.lower ≥ 0
    end
end

@testset "Review fixes regression" begin
    @testset "Duplicate ProductPartition dimensions rejected" begin
        age = AgePartition([0, 18])
        @test_throws ArgumentError ProductPartition(age, age)
    end

    @testset "ContactSurvey ID validation" begin
        # Contacts referencing unknown participant
        @test_throws ArgumentError ContactSurvey(
            DataFrame(part_id=[1, 2], part_age=[5.0, 25.0]),
            DataFrame(part_id=[1, 99], cnt_age=[10.0, 20.0]),
        )
        # Duplicate participant IDs
        @test_throws ArgumentError ContactSurvey(
            DataFrame(part_id=[1, 1], part_age=[5.0, 25.0]),
            DataFrame(part_id=[1], cnt_age=[10.0]),
        )
        # Missing participant ID
        @test_throws ArgumentError ContactSurvey(
            DataFrame(part_id=[1, missing], part_age=[5.0, 25.0]),
            DataFrame(part_id=[1], cnt_age=[10.0]),
        )
    end

    @testset "q-parameter validation" begin
        @test_throws ArgumentError BlockAssortativityParams(q=Dict(:sep => 1.5))
        @test_throws ArgumentError BlockAssortativityParams(q=Dict(:sep => -1.1))
        @test_throws ArgumentError BlockAssortativityParams(q=Dict(:sep => NaN))
        @test_throws ArgumentError BlockAssortativityParams(q=Dict(:sep => Inf))

        # The positional form validates too, whatever the dict's element type,
        # so no construction path can hand the solver a q outside [-1, 1].
        @test_throws ArgumentError BlockAssortativityParams(Dict(:sep => 5.0))
        @test_throws ArgumentError BlockAssortativityParams(Dict(:sep => 5))
        @test_throws ArgumentError BlockAssortativityParams(Dict(:sep => 3 // 2))
        @test_throws ArgumentError BlockAssortativityParams(Dict(:sep => -Inf))

        # The endpoints themselves are valid, and integer input is converted.
        @test BlockAssortativityParams(Dict(:sep => 1.0)).q[:sep] == 1.0
        @test BlockAssortativityParams(Dict(:sep => -1)).q[:sep] === -1.0
        @test isempty(BlockAssortativityParams().q)
    end

    @testset "NGM has no population rescaling; bounds bracket true R₀" begin
        part = AgePartition([0, 18, 65])
        pop = [11000.0, 33000.0, 9500.0]
        totals = [3.0e4 2.0e4 5.0e3; 2.0e4 5.0e4 1.5e4; 5.0e3 1.5e4 2.0e4]
        M = [totals[i, j] / pop[j] for i in 1:3, j in 1:3]
        cm = ContactMatrix(M, part, pop)
        # Reciprocal by construction (symmetric total contacts)
        @test M * Diagonal(pop) ≈ (M * Diagonal(pop))'
        # NGM is just scaled mean contacts — no N[i]/N[j] factor
        K = next_generation_matrix(cm; transmissibility=0.4, recovery_rate=0.5)
        @test K ≈ (0.4 / 0.5) .* M
        R0_true = R₀(cm; transmissibility=0.4, recovery_rate=0.5)
        # Detailed-balance bounds must bracket R₀ for a reciprocal matrix
        db = r0_bounds_detailed_balance(cm; info=:row, transmissibility=0.4, recovery_rate=0.5)
        @test db.lower ≤ R0_true + 1e-8
        @test db.upper ≥ R0_true - 1e-8
        # General row/col/both bounds also bracket
        for s in (:row, :col, :both)
            b = r0_bounds(cm; info=s, transmissibility=0.4, recovery_rate=0.5)
            @test b.lower ≤ R0_true + 1e-8
            @test b.upper ≥ R0_true - 1e-8
        end
    end

    @testset "q-parameter sampler bounds restricted to [-1,1]" begin
        using Random
        age = AgePartition([0, 18]; labels=["child", "adult"])
        sep = CategoricalPartition(:sep; participant_col=:part_sep,
            contact_col=:cnt_sep, levels=["low", "high"])
        prod = age × sep
        interm = SourceStratifiedContactMatrix(
            [3.0 2.0 1.0 1.5; 1.5 1.0 2.5 2.0], age, prod, [100.0, 100.0, 150.0, 150.0])
        base_pop = [200.0, 300.0]
        base_counts = [5.0 2.5; 2.5 4.5] * Diagonal(base_pop)
        base_M = ((base_counts + base_counts') / 2) * Diagonal(1.0 ./ base_pop)
        base_cm = ContactMatrix(base_M, age, base_pop)
        spec = ConstrainedGeneralizedLift(interm; source_map=PartitionMap(prod, age))
        rng = Random.MersenneTwister(1)
        @test_throws ArgumentError sample_constrained_lifts(base_cm, spec, 1; bounds=(-2.0, 2.0), rng=rng)
        @test_throws ArgumentError QParameterSpace(base_cm, spec; bounds=(-2.0, 2.0))
        @test_throws ArgumentError sample_perblock_lifts(base_cm, spec, 1; bounds=(0.0, 1.5), rng=rng)
        @test_throws ArgumentError mcmc_constrained_lifts(base_cm, spec, 1; bounds=(-1.5, 1.5), rng=rng)
        # In-range bounds still work
        @test QParameterSpace(base_cm, spec; bounds=(-1.0, 1.0)) isa QParameterSpace
    end

    @testset "Generalized lift requires reciprocal base" begin
        age = AgePartition([0, 18])
        ses = CategoricalPartition(:ses; levels=["a", "b"])
        nonrecip = ContactMatrix([2.0 0.5; 0.9 1.5], age, [100.0, 200.0])
        spec = GeneralizedLift(ses; distribution=[0.5, 0.5])
        @test_throws ArgumentError generalize(nonrecip, spec)
        # Reciprocal base succeeds
        recip = ContactMatrix([2.0 0.5; 1.0 1.5], age, [100.0, 200.0])
        @test generalize(recip, spec) isa ContactMatrix
    end

    @testset "migrate_coarsen rejects skip_invalid surveys with unset groups" begin
        survey = ContactSurvey(
            DataFrame(part_id=[1, 2], part_age=[5.0, missing]),
            DataFrame(part_id=[1], cnt_age=[10.0]),
        )
        fine = AgePartition([0, 18, 65])
        coarse = AgePartition([0, 65])
        acs = ContactSurveyACSet(survey, fine; skip_invalid=true)
        @test_throws ArgumentError migrate_coarsen(acs, PartitionMap(fine, coarse))
    end

    @testset "compose_uwd validates wiring" begin
        sharers = Dict(
            :home => ContactSharer([1.0 0.0; 0.0 1.0]),
            :work => ContactSharer([0.5 0.5; 0.5 0.5]),
        )
        good = @relation (age,) begin
            home(age)
            work(age)
        end
        @test compose_uwd(good, sharers) ≈ [1.5 0.5; 0.5 1.5]
        # A box wired to an internal junction is not additive composition
        internal = @relation (age,) begin
            home(age)
            work(other)
        end
        @test_throws ArgumentError compose_uwd(internal, sharers)
    end

    @testset "q-lift marginal preservation" begin
        age = AgePartition([0, 18]; labels=["child", "adult"])
        sep = CategoricalPartition(:sep; participant_col=:part_sep,
            contact_col=:cnt_sep, levels=["low", "high"])
        prod = age × sep
        prod_pop = [100.0, 100.0, 150.0, 150.0]
        interm_M = [3.0 2.0 1.0 1.5; 1.5 1.0 2.5 2.0]
        interm = SourceStratifiedContactMatrix(interm_M, age, prod, prod_pop)
        base_pop = [200.0, 300.0]
        base_M = [5.0 2.5; 2.5 4.5]
        base_counts = base_M * Diagonal(base_pop)
        base_counts_sym = (base_counts + base_counts') / 2
        base_M_sym = base_counts_sym * Diagonal(1.0 ./ base_pop)
        base_cm = ContactMatrix(base_M_sym, age, base_pop)
        source_to_age = PartitionMap(prod, age)
        spec = ConstrainedGeneralizedLift(interm; source_map=source_to_age)

        for q_val in [0.3, 0.5, -0.3]
            params = BlockAssortativityParams(q=Dict(:sep => q_val))
            pspec = ParameterizedConstrainedLift(spec; default_params=params)
            result = constrained_generalize(base_cm, pspec)
            C = matrix(result) * Diagonal(population(result))
            # Total contacts must be symmetric (reciprocity)
            @test C ≈ C' atol=1e-10
            # Coarsening back to base must be preserved
            @test matrix(result ↓ age) ≈ matrix(base_cm) atol=1e-10
        end
    end

    @testset "Refinement population mismatch rejected" begin
        p = AgePartition([0, 18, 65])
        M = [2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5]
        pop = [1000.0, 3000.0, 500.0]
        cm = ContactMatrix(M, p, pop)
        fine = AgePartition([0, 5, 18, 30, 65])
        # 5 fine groups: [0,5), [5,18), [18,30), [30,65), 65+
        # coarse pop is [1000, 3000, 500] but this doesn't match aggregated fine pop
        bad_pop = [400.0, 500.0, 1500.0, 1200.0, 600.0]
        @test_throws ArgumentError refine(cm, fine, bad_pop)
    end

    @testset "Epidemic bounds π validation" begin
        K = [2.0 0.5; 0.5 1.5]
        # π doesn't sum to 1
        @test_throws ArgumentError solve_final_size_vector(K, [0.3, 0.3])
        # π has negative values
        @test_throws ArgumentError solve_final_size_vector(K, [0.6, -0.4])
        # π has NaN
        @test_throws ArgumentError solve_final_size_vector(K, [0.5, NaN])
        # Valid case still works
        τ = solve_final_size_vector(K, [0.6, 0.4])
        @test all(τ .>= 0)
        @test all(τ .<= 1)
    end
end

# ---------------------------------------------------------------------------
# Build/coarsen equivariance for activity-vector lifts.
#
# An activity vector `a` (mean contacts per person, per group) can be turned
# into a ContactMatrix, and a ContactMatrix can be coarsened along a fibre map
# that merges fine groups into coarse ones. These two operations should commute:
# coarsening the activity vector and then building should give the same matrix
# as building and then coarsening. If they don't, a model fitted at one spatial
# or demographic resolution can't be interpreted at another.
#
# This is distinct from the coarsen-functoriality test above ("∘ (AgeMap
# composition)"), which composes two coarsenings of the *same* matrix. Here we
# relate two different operations — build and coarsen — so the result depends
# on which lift is used, not just on coarsening itself.
#
# Three findings pinned here:
#   1. The reciprocal lift M[i,j] = a_i*N_i*a_j/D  (D = Σ_k a_k*N_k) commutes
#      for any fibre map, contiguous or not, needing only that each coarse group
#      has nonzero total population (the Lean theorem's hNJ). Both paths reduce to
#      S_I*S_J/(D*N_J) with S_I = Σ_{i∈I} a_i*N_i.
#   2. The naive lift M[i,j] = a_i*a_j/D (missing the N_i factor) is not a valid
#      MeanContacts ContactMatrix: MeanContacts reciprocity requires symmetry of
#      *total* contacts, M[i,j]*N_j == M[j,i]*N_i, which fails whenever group
#      populations differ. So it is a trap under MeanContacts, not a
#      counterexample to (1). The N_i factor is required by ContACT's
#      convention that column = participant (per-capita) and row = contactee
#      (extensive).
#   3. The Britton-Ball assortative/disassortative kernels allocate contacts by
#      walking activity strata in order, so they commute with coarsening only
#      when the fibre map is order-preserving (each coarse group is a contiguous
#      run of fine strata). Merging non-adjacent strata changes the order the
#      algorithm depends on and the mismatch is O(1) in mean-contacts units, not
#      floating-point noise. Normal usage merges adjacent strata, so this is a
#      documented gap rather than a blocker.
#
# ---------------------------------------------------------------------------
@testset "activity lift: build/coarsen equivariance" begin
    function pop_weighted_mean_pushforward(a, N, assignments, n_coarse)
        num = zeros(n_coarse); pop_c = zeros(n_coarse)
        for i in eachindex(a)
            I = assignments[i]
            num[I] += N[i] * a[i]
            pop_c[I] += N[i]
        end
        num ./ pop_c, pop_c
    end

    a = [0.5, 1.5, 2.0, 1.0]
    N = [100.0, 30.0, 60.0, 200.0]
    fine = CategoricalPartition{:activity,Int}(collect(1:4))
    coarse = CategoricalPartition{:activity,Int}(collect(1:2))

    @testset "reciprocal lift commutes for any fibre map" begin
        for assignments in ([1, 1, 2, 2], [1, 2, 1, 2])   # contiguous, non-contiguous
            f = PartitionMap(fine, coarse, assignments)
            cm_fine = proportionate_mixing(a, N, fine)

            # sanity: this construction is already reciprocal (symmetrise is a no-op)
            @test matrix(↔(cm_fine)) ≈ matrix(cm_fine)

            cm_coarse_build_then_coarsen = coarsen(cm_fine, f)

            a_c, N_c = pop_weighted_mean_pushforward(a, N, assignments, 2)
            cm_coarse_coarsen_then_build = proportionate_mixing(a_c, N_c, coarse)

            @test matrix(cm_coarse_build_then_coarsen) ≈
                  matrix(cm_coarse_coarsen_then_build) atol=1e-10
            @test population(cm_coarse_build_then_coarsen) ≈ N_c
        end
    end

    @testset "naive lift without N_i factor is not valid MeanContacts" begin
        # Same D = Σ a_k*N_k as the reciprocal lift, so the N_i factor in the
        # numerator is the only thing that differs between the two.
        D = sum(a .* N)
        M_naive = (a * transpose(a)) ./ D
        cm_naive = ContactMatrix(M_naive, fine, N, MeanContacts())
        # MeanContacts reciprocity requires M[i,j]*N_j == M[j,i]*N_i; fails
        # whenever populations differ, so this is not a valid MeanContacts lift.
        recip_err = maximum(abs.(M_naive .* transpose(N) .- transpose(M_naive .* transpose(N))))
        @test recip_err > 0.5   # measured ≈0.67 on this case — not a rounding artifact
    end

    @testset "assortative/disassortative kernels need an order-preserving fibre map" begin
        row = [5.0, 15.0, 20.0, 10.0]
        col = [8.0, 12.0, 18.0, 12.0]
        contiguous = [1, 1, 2, 2]
        noncontig = [1, 2, 1, 2]

        fiber_sum(M, assignments, n_coarse) = begin
            out = zeros(n_coarse, n_coarse)
            for i in eachindex(assignments), j in eachindex(assignments)
                out[assignments[i], assignments[j]] += M[i, j]
            end
            out
        end
        coarsen_marginal(v, assignments, n_coarse) = begin
            out = zeros(n_coarse)
            for i in eachindex(assignments)
                out[assignments[i]] += v[i]
            end
            out
        end

        for kernel in (:assortative, :disassortative)
            plan_fine = activity_mixing_plan(row, col, kernel)

            # Contiguous fibre map: coarsen-then-build == build-then-coarsen.
            row_c = coarsen_marginal(row, contiguous, 2)
            col_c = coarsen_marginal(col, contiguous, 2)
            @test activity_mixing_plan(row_c, col_c, kernel) ≈
                  fiber_sum(plan_fine, contiguous, 2)

            # Non-contiguous fibre map: genuine counterexample, not noise —
            # order-based transport doesn't commute with reordering the strata.
            row_nc = coarsen_marginal(row, noncontig, 2)
            col_nc = coarsen_marginal(col, noncontig, 2)
            mismatch = maximum(abs.(
                activity_mixing_plan(row_nc, col_nc, kernel) .-
                fiber_sum(plan_fine, noncontig, 2)))
            @test mismatch > 1e-6
        end
    end
end

# ---------------------------------------------------------------------------
# Reconnect UK survey: cross-validation against R reference values
# ---------------------------------------------------------------------------
# These tests use pre-computed R reference matrices (simple day-weighted mean)
# committed as CSV fixtures. They validate that ContACT.jl's compute_matrix
# construction produces identical results when given the same data and weights.
#
# Full-data tests require downloading Zenodo data (~13 MB).
# Run with: CONTACT_RUN_RECONNECT=1 julia --project=. -e 'using Pkg; Pkg.test()'

if get(ENV, "CONTACT_RUN_RECONNECT", "") == "1"

using CSV
using Downloads: download

@testset "Reconnect UK cross-validation" begin
    # Load reference matrices from fixtures
    fixture_dir = joinpath(@__DIR__, "fixtures", "reconnect")

    function load_ref_matrix(filename)
        df = CSV.read(joinpath(fixture_dir, filename), DataFrame)
        Matrix{Float64}(df[:, 2:end])
    end

    ref_age = load_ref_matrix("reconnect_age_matrix_R.csv")
    ref_eth = load_ref_matrix("reconnect_ethnicity_matrix_R.csv")
    ref_coarse = load_ref_matrix("reconnect_age_coarse_matrix_R.csv")
    ref_home = load_ref_matrix("reconnect_age_home_matrix_R.csv")
    ref_work = load_ref_matrix("reconnect_age_work_matrix_R.csv")
    ref_school = load_ref_matrix("reconnect_age_school_matrix_R.csv")
    ref_other = load_ref_matrix("reconnect_age_other_matrix_R.csv")

    # Download Reconnect data from Zenodo
    zenodo_base = "https://zenodo.org/records/17339866/files"
    # CONTACT_RECONNECT_DATA names a directory that keeps the files between runs; CI
    # restores it from a cache. Without it, the files go to a fresh temporary directory.
    data_dir = get(ENV, "CONTACT_RECONNECT_DATA", "")
    data_dir = isempty(data_dir) ? mktempdir() : mkpath(data_dir)

    filenames = [
        "reconnect_participant_common.csv",
        "reconnect_participant_extra.csv",
        "reconnect_contact_common.csv",
        "reconnect_contact_extra.csv",
        "reconnect_sday.csv",
    ]
    for f in filenames
        dest = joinpath(data_dir, f)
        isfile(dest) && continue
        # Up to three attempts, 5 s and then 10 s apart, since Zenodo sometimes stalls.
        # Each downloads to a temporary name first, so an interrupted download never
        # leaves a partial file that a later run would take as complete.
        for attempt in 1:3
            try
                mv(download("$zenodo_base/$f", dest * ".part"), dest)
                break
            catch
                attempt == 3 && rethrow()
                sleep(5 * attempt)
            end
        end
    end

    # Load and join data
    part_common = CSV.read(joinpath(data_dir, "reconnect_participant_common.csv"), DataFrame; missingstring="NA")
    part_extra = CSV.read(joinpath(data_dir, "reconnect_participant_extra.csv"), DataFrame; missingstring="NA")
    sday = CSV.read(joinpath(data_dir, "reconnect_sday.csv"), DataFrame; missingstring="NA")
    cnt_common = CSV.read(joinpath(data_dir, "reconnect_contact_common.csv"), DataFrame; missingstring="NA")
    cnt_extra = CSV.read(joinpath(data_dir, "reconnect_contact_extra.csv"), DataFrame; missingstring="NA")

    participants = innerjoin(part_common, part_extra, on = :part_id)
    participants = innerjoin(participants, sday, on = :part_id)

    # Drop participants with missing dayofweek
    dropmissing!(participants, :dayofweek)

    # Day type & weights (dayofweek: 0=Sunday, 6=Saturday)
    participants.day_type = ifelse.(
        participants.dayofweek .∈ Ref([0, 6]),
        "weekend", "weekday"
    )
    day_counts = combine(groupby(participants, :day_type), nrow => :n)
    total_n = nrow(participants)
    day_counts.sample_prop = day_counts.n ./ total_n
    day_counts.target_prop = ifelse.(day_counts.day_type .== "weekday", 5/7, 2/7)
    day_counts.day_weight = day_counts.target_prop ./ day_counts.sample_prop
    participants = innerjoin(participants, select(day_counts, :day_type, :day_weight), on = :day_type)

    # Contacts
    contacts = innerjoin(cnt_common, cnt_extra, on = [:cont_id, :part_id])
    rename!(participants, :part_age_exact => :part_age)
    participants.part_age = Float64.(participants.part_age)
    rename!(contacts, :cnt_age_exact => :cnt_age)
    dropmissing!(contacts, :cnt_age)
    contacts.cnt_age = Float64.(collect(contacts.cnt_age))
    valid_ids = Set(participants.part_id)
    filter!(row -> row.part_id in valid_ids, contacts)

    survey = ContactSurvey(participants, contacts)

    # -----------------------------------------------------------------------
    # Age partition (16 groups)
    # -----------------------------------------------------------------------
    age_breaks = [0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75]
    age_part = AgePartition(age_breaks)

    @testset "Age matrix matches R reference" begin
        cm = compute_matrix(survey, age_part; weights = :day_weight)
        # R convention: rows are reporter age → transpose of ContACT (cols = reporter)
        # R computes M[reporter, contact] while ContACT has M[contact, reporter]
        # The R CSV has rownames = reporter → ref_age[i,j] = mean contacts of
        # reporter group i with contact group j
        # ContACT: matrix(cm)[i,j] = mean contacts of reporter group j with contact group i
        # So ContACT matrix = transpose(R matrix)
        M_julia = matrix(cm)
        @test size(M_julia) == (16, 16)
        @test isapprox(M_julia, ref_age', atol = 1e-4)
    end

    @testset "Setting-specific matrices match R reference" begin
        settings_ref = Dict(
            "Home" => ref_home,
            "Work" => ref_work,
            "School" => ref_school,
            "Other" => ref_other,
        )
        for (setting, ref) in settings_ref
            cnt_s = filter(row -> row.cnt_location == setting, contacts)
            survey_s = ContactSurvey(participants, cnt_s)
            cm_s = compute_matrix(survey_s, age_part; weights = :day_weight)
            @test isapprox(matrix(cm_s), ref', atol = 1e-4)
        end
    end

    @testset "Setting composition holds exactly" begin
        cms_settings = ContactMatrix[]
        for setting in ["Home", "Work", "School", "Other"]
            cnt_s = filter(row -> row.cnt_location == setting, contacts)
            survey_s = ContactSurvey(participants, cnt_s)
            push!(cms_settings, compute_matrix(survey_s, age_part; weights = :day_weight))
        end
        cm_total = compute_matrix(survey, age_part; weights = :day_weight)
        cm_composed = cms_settings[1] ⊕ cms_settings[2] ⊕ cms_settings[3] ⊕ cms_settings[4]
        @test isapprox(matrix(cm_composed), matrix(cm_total), atol = 1e-10)
    end

    @testset "Ethnicity matrix matches R reference" begin
        eth_levels = ["Asian", "Black", "Mixed", "Other", "White"]
        eth_part = CategoricalPartition(
            :ethnicity, eth_levels;
            participant_col = :part_ethnicity,
            contact_col = :cnt_ethnicity,
        )
        participants_eth = filter(
            row -> !ismissing(row.part_ethnicity) && row.part_ethnicity in eth_levels,
            participants,
        )
        valid_eth_ids = Set(participants_eth.part_id)
        contacts_eth = filter(
            row -> row.part_id in valid_eth_ids &&
                   !ismissing(row.cnt_ethnicity) &&
                   row.cnt_ethnicity in eth_levels,
            contacts,
        )
        survey_eth = ContactSurvey(participants_eth, contacts_eth)
        cm_eth = compute_matrix(survey_eth, eth_part; weights = :day_weight)
        @test isapprox(matrix(cm_eth), ref_eth', atol = 1e-4)
    end

    @testset "Coarse 3×3 matrix matches R reference (direct)" begin
        coarse_part = AgePartition([0, 18, 65])
        cm_coarse = compute_matrix(survey, coarse_part; weights = :day_weight)
        @test isapprox(matrix(cm_coarse), ref_coarse', atol = 1e-4)
    end

    @testset "Symmetrisation is reciprocal and idempotent" begin
        cm = compute_matrix(survey, age_part; weights = :day_weight)
        cm_sym = ↔(cm)
        M_s = matrix(cm_sym)
        N = population(cm_sym)
        n = n_groups(cm_sym)
        # Reciprocity
        for i in 1:n, j in 1:n
            @test isapprox(M_s[i, j] * N[j], M_s[j, i] * N[i], atol = 1e-10)
        end
        # Idempotence
        cm_sym2 = ↔(cm_sym)
        @test isapprox(matrix(cm_sym2), M_s, atol = 1e-14)
    end

    @testset "NGM and R₀ are well-defined" begin
        cm = compute_matrix(survey, age_part; weights = :day_weight)
        cm_sym = ↔(cm)
        τ_val = 0.05
        K = next_generation_matrix(cm_sym; transmissibility = τ_val)
        R0_val = R₀(cm_sym; transmissibility = τ_val)
        @test R0_val > 0
        @test isapprox(R0_val, maximum(abs.(eigvals(K))), rtol = 1e-10)
        # With only ~3.8 known-age contacts and τ=0.05, R₀ is modest
        @test 0.01 < R0_val < 5.0
    end

    @testset "Epidemic bounds bracket true R₀" begin
        cm = compute_matrix(survey, age_part; weights = :day_weight)
        cm_sym = ↔(cm)
        τ_val = 0.05
        K = next_generation_matrix(cm_sym; transmissibility = τ_val)
        R0_val = R₀(cm_sym; transmissibility = τ_val)
        bounds = r0_bounds(K)
        @test bounds.lower ≤ R0_val + 1e-10
        @test R0_val ≤ bounds.upper + 1e-10
    end
end

end # CONTACT_RUN_RECONNECT

end # top-level testset
