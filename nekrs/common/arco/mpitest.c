/* mpitest.c -- a two-minute check of a multi-node MPI launch on arco before a nekRS run trusts it:
 * where each rank landed and which GPUs it sees, then host-buffer ping-pong between rank 0 and the
 * first rank on another node (8 B to 16 MB) and 8-byte allreduce latency over all ranks.
 * nekRS on arco stages MPI traffic through host memory (NEKRS_GPU_MPI = 0 in nekrs.conf), so
 * host buffers are what matter.
 *   mpicc -O2 mpitest.c -I$CUDA_HOME/include -L$CUDA_HOME/lib64 -lcudart -o mpitest
 */
#include <cuda_runtime.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

int main(int argc, char **argv)
{
    int r, n, lr, ln, ndev = -1, peer = -1;
    char host[64], all[64 * 256];
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &r);
    MPI_Comm_size(MPI_COMM_WORLD, &n);
    gethostname(host, sizeof host);
    MPI_Comm local;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &local);
    MPI_Comm_rank(local, &lr);
    MPI_Comm_size(local, &ln);
    cudaGetDeviceCount(&ndev);
    const char *cvd = getenv("CUDA_VISIBLE_DEVICES");
    printf("rank %d/%d on %s: local %d/%d, %d GPUs visible (CUDA_VISIBLE_DEVICES=%s)\n", r, n, host, lr, ln,
           ndev, cvd ? cvd : "unset");
    fflush(stdout);
    if (n > 256) MPI_Abort(MPI_COMM_WORLD, 1);
    MPI_Allgather(host, 64, MPI_CHAR, all, 64, MPI_CHAR, MPI_COMM_WORLD);
    for (int i = 0; i < n; i++)
        if (strcmp(all, all + 64 * i)) { peer = i; break; }
    if (r == 0) printf("ping-pong peer: rank %d on %s\n", peer, peer >= 0 ? all + 64 * peer : "(one node only)");
    if (peer < 0) peer = n - 1;
    size_t sizes[] = {8, 8192, 1 << 20, 16 << 20};
    for (int s = 0; s < 4; s++) {
        size_t b = sizes[s];
        int iters = b >= (1 << 20) ? 50 : 2000;
        char *buf = calloc(b, 1);
        MPI_Barrier(MPI_COMM_WORLD);
        double t0 = MPI_Wtime();
        for (int i = 0; i < iters; i++) {
            if (r == 0) {
                MPI_Send(buf, (int)b, MPI_CHAR, peer, 0, MPI_COMM_WORLD);
                MPI_Recv(buf, (int)b, MPI_CHAR, peer, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            } else if (r == peer) {
                MPI_Recv(buf, (int)b, MPI_CHAR, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                MPI_Send(buf, (int)b, MPI_CHAR, 0, 0, MPI_COMM_WORLD);
            }
        }
        double t = (MPI_Wtime() - t0) / iters / 2;
        if (r == 0) printf("ping-pong %9zu B: %8.2f us one way, %7.2f GB/s\n", b, t * 1e6, b / t / 1e9);
        free(buf);
    }
    double x = r, y;
    MPI_Barrier(MPI_COMM_WORLD);
    double t0 = MPI_Wtime();
    for (int i = 0; i < 5000; i++) MPI_Allreduce(&x, &y, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    double t = (MPI_Wtime() - t0) / 5000;
    if (r == 0) printf("allreduce 8 B over %d ranks: %.2f us (sum %g, expect %g)\nMPITEST OK\n", n, t * 1e6, y,
                       n * (n - 1) / 2.0);
    MPI_Finalize();
    return 0;
}
