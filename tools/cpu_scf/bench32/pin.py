"""Assign two of the launcher's allowed logical CPUs to each Open MPI rank."""
import os
import sys

rank = int(os.environ["OMPI_COMM_WORLD_LOCAL_RANK"])
allowed = sorted(os.sched_getaffinity(0))
size = int(os.environ["OMPI_COMM_WORLD_LOCAL_SIZE"])
if size != int(os.environ["OMPI_COMM_WORLD_SIZE"]) or len(allowed) < 2 * size:
    sys.exit("This benchmark needs one node with two available logical CPUs per rank.")
pair = allowed[2 * rank:2 * rank + 2]
os.sched_setaffinity(0, pair)
if os.sched_getaffinity(0) != set(pair):
    sys.exit("CPU affinity mismatch")
print(f"PIN rank={rank} cpu={pair[0]},{pair[1]}", flush=True)
os.execv(sys.argv[1], sys.argv[1:])
