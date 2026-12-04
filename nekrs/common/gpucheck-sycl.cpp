// gpucheck-sycl <expected GPUs>: SYCL counterpart of gpucheck.cu for Aurora
// (gpu/common/aurora/eo-bundle-lib.sh, good_hosts). Runs a small kernel on every GPU device of the
// node (6 per node with ZE_FLAT_DEVICE_HIERARCHY=COMPOSITE, Aurora's setting
// in November 2026; 12 tiles with FLAT) and prints one line, "<host> OK <n> GPUs" or
// "<host> BAD ...", so a node whose GPUs are missing or fail is left out
// instead of killing the job. Always exits 0 so mpiexec keeps the other ranks.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <unistd.h>

#include <sycl/sycl.hpp>

int main(int argc, char** argv)
{
    const int expected = argc > 1 ? atoi(argv[1]) : 1;
    char host[256];
    gethostname(host, sizeof(host));
    if (char* dot = strchr(host, '.')) {
        *dot = 0;
    }

    try {
        const auto devices = sycl::device::get_devices(sycl::info::device_type::gpu);
        const int n = static_cast<int>(devices.size());
        if (n < expected) {
            printf("%s BAD %d of %d GPUs\n", host, n, expected);
            return 0;
        }
        for (int d = 0; d < n; d++) {
            sycl::queue q(devices[d]);
            int* x = sycl::malloc_device<int>(1, q);
            q.single_task([=]() { *x = 1; }).wait();
            int h = 0;
            q.memcpy(&h, x, sizeof(int)).wait();
            sycl::free(x, q);
            if (h != 1) {
                printf("%s BAD GPU %d: kernel result %d\n", host, d, h);
                return 0;
            }
        }
        printf("%s OK %d GPUs\n", host, n);
    } catch (const std::exception& e) {
        printf("%s BAD %s\n", host, e.what());
    }
    return 0;
}
