"""Exercise the single-point partition log reader without running SCF."""
import unittest

from report import grid_tables


class PartitionReport(unittest.TestCase):
    def setUp(self):
        self.log = "\n".join([
            "CPU_GRID_COST step=0 layout=native arithmetic=100 dispatch=110 matrix=3 exchange=0 "
            "streaming=90 peak_elements=5 elements=8 wire=0 delta=0",
            "CPU_GRID_COST step=0 layout=rectangle arithmetic=60 dispatch=70 matrix=4 exchange=2 "
            "streaming=75 peak_elements=6 elements=9 wire=16 delta=-8",
            "CPU_GRID_BOX step=0 rank=1 active=1 old_hits=0 new_hits=1 failed=0 old_images=0 "
            "new_images=1 old_work=0 new_work=25 layout=rectangle",
            "CPU_GRID_BOX step=0 rank=0 active=1 old_hits=2 new_hits=1 failed=0 old_images=2 "
            "new_images=1 old_work=50 new_work=25 layout=rectangle",
            "CPU_GRID_EXCHANGE step=0 rank=0 fields=5 densities=4 bytes_each=64 copy_s=0.5 message_s=1 skipped_bytes=0",
            "CPU_GRID_EXCHANGE step=0 rank=1 fields=5 densities=4 bytes_each=0 copy_s=0.1 message_s=1 skipped_bytes=8",
        ])

    def test_partition(self):
        costs, owners = grid_tables(self.log, 2, "sample")
        self.assertEqual([v["chosen"] for v in costs], [0, 1])
        self.assertEqual([v["bytes_each"] for v in owners], ["64", "0"])

    def test_native_without_an_alternative(self):
        line = ("CPU_GRID_BOX step=0 rank={} active=0 old_hits=1 new_hits=1 failed=0 old_images=1 "
                "new_images=1 old_work=25 new_work=25 layout=native")
        costs, owners = grid_tables(line.format(1) + "\n" + line.format(0), 2, "native")
        self.assertEqual(costs, [])
        self.assertNotIn("message_s", owners[1])

    def test_incomplete_or_inconsistent(self):
        for bad in (self.log.replace("bytes_each=64", "bytes_each=32"),
                    self.log.replace("delta=-8", "delta=0"),
                    self.log.replace("message_s=1", "message_s=nan"),
                    self.log.replace("new_hits=1", "new_hits=2"),
                    self.log.replace("rank=0 active=1", "rank=0 active=0"),
                    self.log.replace("rank=1 fields", "rank=0 fields"),
                    self.log + "\n" + self.log):
            with self.subTest(log=bad):
                with self.assertRaises(ValueError):
                    grid_tables(bad, 2, "corrupt")


if __name__ == "__main__":
    unittest.main()
