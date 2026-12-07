import unittest

import numpy as np

from evolution import evolve, mesh_spec


class DifferentialEvolution(unittest.TestCase):
    def test_bounds_and_reproducibility(self):
        def experiment():
            path = []
            def measure(vectors,generation):
                self.assertTrue(np.all((0 <= vectors) & (vectors <= 1)))
                path.append(vectors.copy())
                return [(0,float(np.sum((v-.3)**2)),0) for v in vectors]
            history = []
            evolve(measure,lambda g,b,s: history.append(b),size=10,generations=8,patience=12,seed=8)
            self.assertTrue(all(b<=a for a,b in zip(history,history[1:])))
            self.assertTrue(np.any(path[1]!=path[2]))
            return np.vstack(path)
        np.testing.assert_array_equal(experiment(),experiment())

    def test_patience_requires_a_feasible_solution(self):
        for tier,expected in [(0,(2,"stalled")),(1,(5,"generation_budget"))]:
            stop = evolve(lambda vectors,g:[(tier,1,1)]*len(vectors),lambda *args:None,
                          size=4,generations=5,patience=2,seed=1)
            self.assertEqual(stop,expected)

    def test_extreme_targets(self):
        self.assertEqual(mesh_spec(np.array([1.,0.,0.,1.])),(6000,15.625,0,"both"))
        coarse,fine,upper,head = mesh_spec(np.array([0.,1.,0.,0.]))
        self.assertLess(fine,coarse)
        self.assertGreater(upper,0)
        self.assertEqual(head,"none")


if __name__=="__main__":
    unittest.main()
