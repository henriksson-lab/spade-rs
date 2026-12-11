#include <mpi.h>

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

typedef struct {
    MPI_Comm communicator;
    int owns_runtime;
} SpadesMpiWorld;

int spades_mpi_initialize(SpadesMpiWorld **result, int *rank, int *size) {
    *result = NULL;
    int initialized, finalized;
    int status = MPI_Initialized(&initialized);
    if (status != MPI_SUCCESS) return status;
    status = MPI_Finalized(&finalized);
    if (status != MPI_SUCCESS) return status;
    if (finalized) return MPI_ERR_OTHER;

    int provided, is_main;
    if (!initialized) {
        status = MPI_Init_thread(NULL, NULL, MPI_THREAD_FUNNELED, &provided);
        if (status != MPI_SUCCESS) return status;
    } else {
        status = MPI_Query_thread(&provided);
        if (status != MPI_SUCCESS) return status;
    }
    status = MPI_Is_thread_main(&is_main);
    if (status != MPI_SUCCESS || provided < MPI_THREAD_FUNNELED || !is_main) {
        if (!initialized) MPI_Finalize();
        return status == MPI_SUCCESS ? MPI_ERR_OTHER : status;
    }

    SpadesMpiWorld *world = malloc(sizeof(*world));
    MPI_Comm communicator = MPI_COMM_NULL;
    int allocated = world != NULL;
    int all_allocated = 0;
    status = MPI_Allreduce(&allocated, &all_allocated, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if (status == MPI_SUCCESS && all_allocated) {
        status = MPI_Comm_dup(MPI_COMM_WORLD, &communicator);
        if (status == MPI_SUCCESS) status = MPI_Comm_set_errhandler(communicator, MPI_ERRORS_RETURN);
        if (status == MPI_SUCCESS) status = MPI_Comm_rank(communicator, rank);
        if (status == MPI_SUCCESS) status = MPI_Comm_size(communicator, size);
        if (status == MPI_SUCCESS) {
            *world = (SpadesMpiWorld){communicator, !initialized};
            *result = world;
            return status;
        }
    }

    free(world);
    if (communicator != MPI_COMM_NULL) MPI_Comm_free(&communicator);
    if (!initialized) MPI_Finalize();
    return status == MPI_SUCCESS ? MPI_ERR_NO_MEM : status;
}

int spades_mpi_finalize(SpadesMpiWorld *world) {
    const int owns_runtime = world->owns_runtime;
    int status = MPI_Comm_free(&world->communicator);
    free(world);
    if (owns_runtime) {
        int finalize_status = MPI_Finalize();
        if (status == MPI_SUCCESS) status = finalize_status;
    }
    return status;
}

int spades_mpi_barrier(const SpadesMpiWorld *world) {
    return MPI_Barrier(world->communicator);
}

int spades_mpi_broadcast(const SpadesMpiWorld *world, uint8_t *bytes, int count, int root) {
    return MPI_Bcast(bytes, count, MPI_BYTE, root, world->communicator);
}

int spades_mpi_send(const SpadesMpiWorld *world, const uint8_t *bytes, int count,
                    int rank, int tag) {
    return MPI_Send(bytes, count, MPI_BYTE, rank, tag, world->communicator);
}

int spades_mpi_recv(const SpadesMpiWorld *world, uint8_t *bytes, int count, int rank, int tag) {
    return MPI_Recv(bytes, count, MPI_BYTE, rank, tag < 0 ? MPI_ANY_TAG : tag,
                    world->communicator, MPI_STATUS_IGNORE);
}

int spades_mpi_min_rank(const SpadesMpiWorld *world, int *rank) {
    return MPI_Allreduce(MPI_IN_PLACE, rank, 1, MPI_INT, MPI_MIN, world->communicator);
}

int spades_mpi_sum_u64(const SpadesMpiWorld *world, uint64_t *values, int count) {
    return MPI_Allreduce(MPI_IN_PLACE, values, count, MPI_UINT64_T, MPI_SUM, world->communicator);
}

int spades_mpi_sum_u32(const SpadesMpiWorld *world, uint32_t *values, int count) {
    return MPI_Allreduce(MPI_IN_PLACE, values, count, MPI_UINT32_T, MPI_SUM, world->communicator);
}

int spades_mpi_bit_reduce(const SpadesMpiWorld *world, uint8_t *values, int count, int use_and) {
    MPI_Op operation = use_and ? MPI_BAND : MPI_BOR;
    return MPI_Allreduce(MPI_IN_PLACE, values, count, MPI_UNSIGNED_CHAR, operation, world->communicator);
}

int spades_mpi_abort(const SpadesMpiWorld *world, int status) {
    return MPI_Abort(world->communicator, status);
}
