// Closes the region opened by FpStrictBegin.h. Intentionally has no include guard.
#if defined(CYPHYS_DETERMINISTIC) && CYPHYS_DETERMINISTIC
#    if defined(_MSC_VER) && !defined(__clang__)
#        pragma float_control(pop)
#    elif defined(__clang__)
#        pragma float_control(pop)
#    endif
#endif
