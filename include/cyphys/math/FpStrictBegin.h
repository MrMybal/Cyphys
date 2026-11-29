// Cyphys floating-point guard, opened after the #includes of every public math header and closed by
// FpStrictEnd.h. Intentionally has no include guard.
//
// The math types are header-only inline code, so a consumer compiles its own copies of them; with
// /fp:fast, -ffast-math or FMA contraction those copies (which the linker may also pick for calls made
// from inside Cyphys) would break bit-exact determinism. Deterministic builds therefore reject fast-math
// consumers and force precise, non-contracted evaluation inside Cyphys headers.
#if defined(CYPHYS_DETERMINISTIC) && CYPHYS_DETERMINISTIC
#    if defined(__FAST_MATH__)
#        error "Cyphys (CYPHYS_DETERMINISTIC=1) cannot be used from code compiled with -ffast-math."
#    endif
#    if defined(_MSC_VER) && !defined(__clang__)
#        if defined(_M_FP_FAST)
#            error "Cyphys (CYPHYS_DETERMINISTIC=1) cannot be used from code compiled with /fp:fast."
#        endif
#        pragma float_control(precise, on, push)
#    elif defined(__clang__)
// push/pop restores the consumer's own contraction state afterwards. Note: with -ffp-contract=fast Clang
// contracts in the backend and ignores these pragmas; use the default (on), off or fast-honor-pragmas.
#        pragma float_control(push)
#        pragma clang fp contract(off)
#    endif
#endif
