import os
import unittest
from unittest.mock import patch
import networkx as nx
import crfiber as cf

class Fibers(unittest.TestCase):
    def check_fiber(self, G, methods, size):
        self.assertEqual(cf.count_fiber(G), size)
        for method in methods:
            with self.subTest(method=method):
                output = list(cf.enumerate_fiber(G, method))
                self.assertEqual(len(output), size)
                for i,H in enumerate(output):
                    self.assertTrue(nx.is_connected(H))
                    self.assertTrue(cf.wl_equivalent(G,H))
                    self.assertTrue(all(not nx.is_isomorphic(H,J) for J in output[:i]))

    @patch.dict(os.environ, {"WL_FIBER_GENG":"", "WL_FIBER_GENREG":""})
    def test_small_singletons(self):
        for G in (nx.path_graph(4),nx.cycle_graph(4),nx.complete_graph(4)):
            self.check_fiber(G, cf.METHODS, 1)

    @patch.dict(os.environ, {"WL_FIBER_GENG":"", "WL_FIBER_GENREG":""})
    def test_nonregular_fiber(self):
        self.check_fiber(nx.from_graph6_bytes(b"EtPG"), cf.METHODS, 2)

    @patch.dict(os.environ, {"WL_FIBER_GENG":"", "WL_FIBER_GENREG":""})
    def test_cubic_six(self):
        self.check_fiber(nx.Graph(nx.complete_bipartite_graph(3,3).edges()),
                         [m for m in cf.METHODS if m != "endpoint-pairing"], 2)

if __name__ == "__main__":
    unittest.main()
