"""
    fused_product(A, B) -> SMatrix

Matrix product with a fixed rounding (Amendment D115). For `SMatrix` factors with the same element type `Float32` or `Float64`,
entry `(i, j)` is `A[i, 1] * B[1, j]` followed by `acc = fma(A[i, q], B[q, j], acc)` for `q = 2..p` in ascending order: the order
of the StaticArrays product, but with every fusion explicit, so the result does not depend on the number of columns of `B`, on the
call site or on the CPU (`muladd` lets the compiler decide). Any other element type gets `A * B`. Not exported.
"""
@inline function fused_product(A::SMatrix{M, P, T}, B::SMatrix{P, N, T}) where {M, P, N, T <: Union{Float32, Float64}}
    # no MMatrix scratch: under --check-bounds=yes it can end up on the heap in the propagation loop (D168)
    return SMatrix{M, N, T}(ntuple(k -> _fused_entry(A, B, mod1(k, M), cld(k, M)), Val(M * N)))
end
@inline function _fused_entry(A::SMatrix{M, P}, B, i, j) where {M, P}
    acc = @inbounds A[i, 1] * B[1, j]
    for q in 2:P
        acc = @inbounds fma(A[i, q], B[q, j], acc)
    end
    return acc
end
@inline fused_product(A, B) = A * B
