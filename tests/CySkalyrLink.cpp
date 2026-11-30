// CySkalyr is wired into Cyphys: the headers and the linked library are the same version, the
// library and this translation unit are compiled without FMA contraction or fast-math, one CySokl
// is linked, and the flavour (static / shared) is the one the build asked for.

#include <cyskalyr/batch/Dispatch.h>
#include <cyskalyr/core/Approx.h>
#include <cyskalyr/core/Version.h>

#include <cstdio>

namespace {

int gFailures = 0;

void check(bool ok, const char* what, int line) {
    if (!ok) {
        ++gFailures;
        std::fprintf(stderr, "FAILED line %d: %s\n", line, what);
    }
}

#define CYPHYS_CHECK(expr) check((expr), #expr, __LINE__)

} // namespace

int main() {
    const cysokl::Version linked = cyskalyr::linkedVersion();
    const cysokl::Version headers = cyskalyr::kCySkalyrVersion;
    std::printf("CySkalyr headers %u.%u.%u, linked %u.%u.%u (%s), CySokl headers %u.%u.%u, linked %u.%u.%u\n",
                unsigned{headers.major}, unsigned{headers.minor}, unsigned{headers.patch}, unsigned{linked.major},
                unsigned{linked.minor}, unsigned{linked.patch},
#if defined(CYSKALYR_SHARED)
                "shared",
#else
                "static",
#endif
                unsigned{cysokl::kCySoklVersion.major}, unsigned{cysokl::kCySoklVersion.minor},
                unsigned{cysokl::kCySoklVersion.patch}, unsigned{cysokl::linkedVersion().major},
                unsigned{cysokl::linkedVersion().minor}, unsigned{cysokl::linkedVersion().patch});

    CYPHYS_CHECK(linked == cyskalyr::kCySkalyrVersion);
    CYPHYS_CHECK(cyskalyr::kCySkalyrVersion.major == 0 && cyskalyr::kCySkalyrVersion.minor >= 7);
    // One CySokl per process: the one CySkalyr was built against is the one linked here.
    CYPHYS_CHECK(cyskalyr::builtAgainstCySoklVersion() == cysokl::linkedVersion());
    CYPHYS_CHECK(cysokl::linkedVersion() == cysokl::kCySoklVersion);
    CYPHYS_CHECK(cyskalyr::libraryFloatEnvironmentIsStrict());
    CYPHYS_CHECK(cyskalyr::floatEnvironmentIsStrict());
#if defined(CYSKALYR_SHARED)
    CYPHYS_CHECK(CYPHYS_EXPECT_CYSKALYR_SHARED == 1);
#else
    CYPHYS_CHECK(CYPHYS_EXPECT_CYSKALYR_SHARED == 0);
#endif
    // The kernel tier resolves (first call through the dispatch).
    std::printf("CySkalyr kernel backend: %d\n", static_cast<int>(cyskalyr::activeKernelBackend()));

    if (gFailures != 0) {
        std::fprintf(stderr, "cyphys_cyskalyr_link: %d failure(s)\n", gFailures);
        return 1;
    }
    std::printf("cyphys_cyskalyr_link: OK\n");
    return 0;
}
