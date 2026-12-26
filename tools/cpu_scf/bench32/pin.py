"""Assign two of the launcher's allowed logical CPUs to each Open MPI rank."""
import os
import sys

rank = int(os.environ["OMPI_COMM_WORLD_LOCAL_RANK"])
allowed = sorted(os.sched_getaffinity(0))
if len(allowed) < 8 or int(os.environ["OMPI_COMM_WORLD_LOCAL_SIZE"]) != 4:
    sys.exit("This benchmark needs one node with four local ranks and eight available logical CPUs.")
pair = allowed[2 * rank:2 * rank + 2]
os.sched_setaffinity(0, pair)
if os.sched_getaffinity(0) != set(pair):
    sys.exit("CPU affinity mismatch")
print(f"PIN rank={rank} cpu={pair[0]},{pair[1]}", flush=True)
os.execv(sys.argv[1], sys.argv[1:])
