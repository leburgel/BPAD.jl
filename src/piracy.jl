# type piracy patches

function ChainRulesCore.rrule(::typeof(unitcell), state::InfinitePEPS)
    tensors = unitcell(state)
    function unitcell_pullback(Δtensors_)
        Δtensors = unthunk(Δtensors_)
        return NoTangent(), InfinitePEPS(Δtensors)
    end
    return tensors, unitcell_pullback
end

function ChainRulesCore.rrule(::Type{InfinitePEPS}, A::Matrix{<:PEPSTensor})
    network = InfinitePEPS(A)
    function InfinitePEPS_pullback(Δnetwork_)
        Δnetwork = unthunk(Δnetwork_)
        return NoTangent(), unitcell(Δnetwork)
    end
    return network, InfinitePEPS_pullback
end

# if we need this, something went wrong...
_reconstruct_tangent(Δy, _) = Δy
function _reconstruct_tangent(Δy::Tangent, x)
    return ChainRulesCore.construct(typeof(x), ChainRulesCore.backing(Δy))
end

# add rrule for PEPSKit.twistdual through dummy out-of-place function
function _twistdual(t::AbstractTensorMap, i::Int)
    isdual(space(t, i)) || return t
    return twist(t, i)
end
function _twistdual(t::AbstractTensorMap, is)
    is′ = filter(i -> isdual(space(t, i)), is)
    return twist(t, is′)
end
function ChainRulesCore.rrule(
        config::RuleConfig, ::typeof(twistdual), t::AbstractTensorMap, i
    )
    tout, twistdual_pullback = rrule_via_ad(config, _twistdual, t, i)
    return tout, twistdual_pullback
end
