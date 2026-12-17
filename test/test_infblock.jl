using InfiniteArrays, BlockArrays, ArrayLayouts, LazyArrays, Test
using InfiniteArrays: OneToInf, RealInfinity
using Base: oneto
using LazyArrays: LazyArrayStyle
using BlockArrays: BlockTridiagonal
using LinearAlgebra: Bidiagonal, triu

const InfiniteArraysBlockArraysExt = Base.get_extension(InfiniteArrays, :InfiniteArraysBlockArraysExt)
const BlockTriPertToeplitz = InfiniteArraysBlockArraysExt.BlockTriPertToeplitz

# an infinite matrix with LazyLayout
struct InfLazyMatrix <: LazyArrays.LazyMatrix{Int} end
Base.size(::InfLazyMatrix) = (ℵ₀, ℵ₀)
Base.getindex(::InfLazyMatrix, k::Int, j::Int) = k + j


@testset "∞-block arrays" begin
    @testset "blockedonetoinf" begin
        b = blockedrange(OneToInf())
        b2 = b .+ b;
        for i in 1:10
            @test b2[Block(i)] == b[Block(i)] + b[Block(i)]
        end

        @test blocklengths(blockedrange(Ones{Int}(∞))) ≡ Ones{Int}(∞)
    end

    @testset "fixed block size" begin
        k = Base.OneTo.(oneto(∞))
        n = Fill.(oneto(∞), oneto(∞))
        @test broadcast(length, k) ≡ map(length, k) ≡ OneToInf()
        @test broadcast(length, n) ≡ map(length, n) ≡ OneToInf()

        b = mortar(Fill([1, 2], ∞))
        @test blockaxes(b, 1) ≡ Block.(OneToInf())
        @test b[Block(5)] == [1, 2]
        @test b[Block.(2:∞)][Block.(2:10)] == b[Block.(3:11)]
        @test exp.(b)[Block.(2:∞)][Block.(2:10)] == exp.(b[Block.(3:11)])

        @test blockedrange(Vcat(2, Fill(3, ∞))) isa BlockedOneTo{<:Any,<:InfiniteArrays.InfStepRange}

        c = BlockedArray(1:∞, Vcat(2, Fill(3, ∞)))
        @test c[Block.(2:∞)][Block.(2:10)] == c[Block.(3:11)]

        @test length(axes(b, 1)) ≡ ℵ₀
        @test last(axes(b, 1)) ≡ ℵ₀
        @test Base.BroadcastStyle(typeof(b)) isa LazyArrayStyle{1}
    end

    @testset "1:∞ blocks" begin
        a = blockedrange(oneto(∞))
        @test axes(a, 1) == a
        o = Ones((a,))
        @test Base.BroadcastStyle(typeof(a)) isa LazyArrayStyle{1}
        b = exp.(a)
        @test axes(b, 1) == a
        @test o .* b isa typeof(b)
        @test b .* o isa typeof(b)
    end

    @testset "padded" begin
        c = BlockedArray([1; 0; 2; zeros(∞)], Vcat(2, Fill(3, ∞)))
        @test c + c isa BlockedVector
        @test MemoryLayout(c) isa LazyArrays.PaddedColumns
        @test MemoryLayout(c[Block.(2:∞)]) isa LazyArrays.PaddedColumns
        @test c[Block.(2:∞)][Block(1)] == [2,0,0]
    end

    @testset "infinite blocked views" begin
        A = BlockedArray(InfLazyMatrix(), Vcat(2, Fill(3, ∞)), Vcat(2, Fill(3, ∞)))
        @test MemoryLayout(view(A, 1:2, :)) isa LazyLayout
        @test A[1:2, :] isa SubArray
        @test A[1:2, :][:,1:3] == [2 3 4; 3 4 5]
        @test A[:, 1:2] isa SubArray
        @test A[:, 1:2][1:3,:] == [2 3; 3 4; 4 5]

        B = BlockedArray(BroadcastArray(+, 1:∞, (1:∞)'), Vcat(2, Fill(3, ∞)), Vcat(2, Fill(3, ∞)))
        @test B[1:2, :] isa BlockedMatrix{Int,<:BroadcastMatrix}
        @test B[1:2, :][:,1:3] == [2 3 4; 3 4 5]
        @test B[:, 1:2] isa BlockedMatrix{Int,<:BroadcastMatrix}
        @test B[:, 1:2][1:3,:] == [2 3; 3 4; 4 5]
    end

    @testset "infinite blocked Fill views" begin
        for (x, F) in ((Ones(∞), Ones), (Zeros(∞), Zeros), (Fill(2.0, ∞), Fill))
            b = BlockedVector(x, Ones{Int}(∞))
            v = view(b, 2:∞)
            @test ArrayLayouts.sub_materialize(v) isa F{Float64,1,Tuple{OneToInf{Int}}}
            @test b[2:∞] isa F{Float64,1,Tuple{OneToInf{Int}}}
            @test b[2:∞][1:5] == x[1:5]
        end
        for (X, F) in ((Ones(∞,∞), Ones), (Zeros(∞,∞), Zeros), (Fill(2.0, ∞, ∞), Fill))
            B = BlockedMatrix(X, Ones{Int}(∞), Ones{Int}(∞))
            @test B[2:∞, 2:∞] isa F{Float64,2,NTuple{2,OneToInf{Int}}}
            @test B[1:3, 2:∞] isa F{Float64,2,Tuple{Base.OneTo{Int},OneToInf{Int}}}
            @test B[2:∞, 1:3] isa F{Float64,2,Tuple{OneToInf{Int},Base.OneTo{Int}}}
            @test B[2:∞, 1:3][1:4,:] == X[1:4,1:3]
        end
    end

    @testset "columns of inverses with infinite blocked axes" begin
        ax = BlockedOneTo(oneto(∞))
        A = BlockedMatrix(Bidiagonal(Fill(1.0,∞), Fill(-1.0,∞), :U), (ax, ax))
        Ai = ApplyArray(inv, A)
        @test axes(view(Ai, :, 1)) == (ax,)
        @test Ai[1:10,1:10] == triu(ones(10,10))
        @test Ai[3,4] == 1
    end


    @testset "triangle recurrences" begin
        @testset "n and k" begin
            n = mortar(Fill.(oneto(∞), oneto(∞)))
            k = mortar(Base.OneTo.(oneto(∞)))

            @test n[Block(5)] ≡ layout_getindex(n, Block(5)) ≡ view(n, Block(5)) ≡ Fill(5, 5)
            @test k[Block(5)] ≡ layout_getindex(k, Block(5)) ≡ view(k, Block(5)) ≡ Base.OneTo(5)
            @test Base.BroadcastStyle(typeof(n)) isa LazyArrays.LazyArrayStyle{1}
            @test Base.BroadcastStyle(typeof(k)) isa LazyArrays.LazyArrayStyle{1}

            N = 1000
            v = view(n, Block.(Base.OneTo(N)))
            @test view(v, Block(2)) ≡ Fill(2, 2)
            @test axes(v) isa Tuple{BlockedOneTo{Int,ArrayLayouts.RangeCumsum{Int64,Base.OneTo{Int64}}}}
            @test @allocated(axes(v)) ≤ 40

            dest = BlockedArray{Float64}(undef, axes(v))
            @test copyto!(dest, v) == v
            @test @allocated(copyto!(dest, v)) ≤ 40

            v = view(k, Block.(Base.OneTo(N)))
            @test view(v, Block(2)) ≡ Base.OneTo(2)
            @test axes(v) isa Tuple{BlockedOneTo{Int,ArrayLayouts.RangeCumsum{Int64,Base.OneTo{Int64}}}}
            @test @allocated(axes(v)) ≤ 40
            @test copyto!(dest, v) == v

            @testset "stack overflow" begin
                i = Base.to_indices(k, (Block.(2:∞),))[1].indices
                @test last(i) == ℵ₀
            end

            v = view(k, Block.(2:∞))
            @test Base.BroadcastStyle(typeof(v)) isa LazyArrayStyle{1}
            @test v[Block(1)] == 1:2
            @test v[Block(1)] ≡ k[Block(2)] ≡ Base.OneTo(2)

            @test axes(n, 1) isa BlockedOneTo{Int,ArrayLayouts.RangeCumsum{Int64,OneToInf{Int64}}}
        end
    end

    @testset "blockdiag" begin
        D = Diagonal(mortar(Fill.((-(0:∞) - (0:∞) .^ 2), 1:2:∞)))
        x = [randn(5); zeros(∞)]
        x̃ = BlockedArray(x, (axes(D, 1),))
        @test (D*x)[1:10] == (D*x̃)[1:10]
    end

    @testset "sortedunion" begin
        a = cumsum(1:2:∞)
        @test BlockArrays.sortedunion(a, a) ≡ a
        @test BlockArrays.sortedunion([∞], a) ≡ BlockArrays.sortedunion(a, [∞]) ≡ a
        @test BlockArrays.sortedunion([∞], [∞]) == [∞]

        b = Vcat([1, 2], 3:∞)
        c = Vcat(1, 3:∞)
        @test BlockArrays.sortedunion(b, b) ≡ b
        @test BlockArrays.sortedunion(c, c) ≡ c
    end

    @testset "Algebra" begin
        @testset "Triangle OP recurrences" begin
            k = mortar(Base.OneTo.(1:∞))
            n = mortar(Fill.(1:∞, 1:∞))
            @test k[Block.(2:3)] isa BlockArray
            @test n[Block.(2:3)] isa BlockArray
            @test k[Block.(2:3)] == [1, 2, 1, 2, 3]
            @test n[Block.(2:3)] == [2, 2, 3, 3, 3]
            @test blocksize(BroadcastVector(exp, k)) == (ℵ₀,)
            @test BroadcastVector(exp, k)[Block.(2:3)] == exp.([1, 2, 1, 2, 3])
            # BroadcastVector(+,k,n)
        end
        # Multivariate OPs Corollary (3)
        # n = 5
        # BlockTridiagonal(Zeros.(1:∞,2:∞),
        #         (n -> Diagonal(((n+2).+(0:n)))/ (2n + 2)).(0:∞),
        #         Zeros.(2:∞,1:∞))
    end

    @testset "findblock at +∞, HarmonicOrthogonalPolynomials#88" begin
        @test findblock(blockedrange(1:2:∞), RealInfinity()) == Block(ℵ₀)
    end

    @testset "maximum of Inf Block Range" begin
        # See https://github.com/JuliaApproximation/HarmonicOrthogonalPolynomials.jl/pull/89
        @test maximum(Block.(Base.OneTo(Integer(+∞)))) == Block(ℵ₀)
    end

    @testset "BlockTridiagonal Pert Toeplitz" begin
        A = BlockTridiagonal(Vcat([fill(1.0, 2, 1), Matrix(1.0I, 2, 2), Matrix(1.0I, 2, 2), Matrix(1.0I, 2, 2)], Fill(Matrix(1.0I, 2, 2), ∞)),
                                Vcat([zeros(1, 1)], Fill(zeros(2, 2), ∞)),
                                Vcat([fill(1.0, 1, 2), Matrix(1.0I, 2, 2)], Fill(Matrix(1.0I, 2, 2), ∞)))

        @test A isa BlockTriPertToeplitz
        @test A[Block.(1:2), Block(1)] == A[1:3, 1:1] == reshape([0.0, 1.0, 1.0], 3, 1)

        @test (A-I)[1:100, 1:100] == A[1:100, 1:100] - I
        @test (A+I)[1:100, 1:100] == A[1:100, 1:100] + I
        @test (I+A)[1:100, 1:100] == I + A[1:100, 1:100]
        @test (I-A)[1:100, 1:100] == I - A[1:100, 1:100]

        @test (A-im*I)[1:100, 1:100] == A[1:100, 1:100] - im * I
        @test (A+im*I)[1:100, 1:100] == A[1:100, 1:100] + im * I
        @test (im*I+A)[1:100, 1:100] == im * I + A[1:100, 1:100]
        @test (im*I-A)[1:100, 1:100] == im * I - A[1:100, 1:100]

        @test (A'-I)[1:100, 1:100] == A'[1:100, 1:100] - I
        @test (A'+I)[1:100, 1:100] == A'[1:100, 1:100] + I
        @test (I+A')[1:100, 1:100] == I + A'[1:100, 1:100]
        @test (I-A')[1:100, 1:100] == I - A'[1:100, 1:100]

        @test BlockTridiagonal(A')[Block.(1:10),Block.(1:10)] == A[Block.(1:10),Block.(1:10)]'
    end

    @testset "Bi/Diagonal mortar" begin
        A = mortar(Diagonal(Fill([1 2; 3 4], ∞)))
        @test A[Block(1,1)] == [1 2; 3 4]

        B = mortar(Bidiagonal(Fill([1 2; 3 4], ∞), Fill([1 2; 3 4], ∞), :U))
        @test B[Block(1,1)] == [1 2; 3 4]
    end
end