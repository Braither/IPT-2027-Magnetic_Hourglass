import unittest
from redes import distancia_segmento,red_geometrica,persistencia,componentes

class TestRedes(unittest.TestCase):
    def test_finite_segment_and_endpoint(self):
        self.assertEqual(distancia_segmento((2,1),(0,0),(1,0)),(2**.5,(1.,0.),1.))
        self.assertEqual(distancia_segmento((.5,1),(0,0),(1,0)),(1.,(.5,0.),.5))
    def test_distinct_geometric_and_forces(self):
        edges=red_geometrica({1:(0,0),2:(.9,0),3:(4,0)},{1:.5,2:.5,3:.5})
        self.assertEqual(set(edges),{(1,2)})
        self.assertIsNone(edges[(1,2)]['force_N'])
        self.assertEqual(sorted(map(len,componentes({1,2,3},edges))),[1,2])
        self.assertEqual(persistencia(edges,{}),{'retention':0.,'jaccard':0.,'created':0,'destroyed':1})

if __name__ == '__main__': unittest.main()
