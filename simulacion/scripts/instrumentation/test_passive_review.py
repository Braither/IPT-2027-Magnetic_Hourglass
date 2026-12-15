"""Deterministic checks for the crossed sensitivity and episode review."""

import math
import unittest
from types import SimpleNamespace

import numpy as np

from review_archive import common_grid
from review_events import active_rates, axial_summary, deduplicate
from review_sensitivity import frame_energies, integral_at, integrate_cells, sample_indices
from review_snapshots import bridge_state


class TestPassiveReview(unittest.TestCase):
    def test_common_grid_keeps_phase_shifted_native_times(self):
        grid=common_grid([.004,.014,.024],.010,.025)
        self.assertEqual(list(grid),[.004,.014,.024])
        np.testing.assert_allclose([row["comparison_time_s"] for row in grid.values()],[0,.01,.02])
        np.testing.assert_allclose([row["comparison_offset_s"] for row in grid.values()],[.004]*3)
        self.assertEqual(list(common_grid([0,.002,.004,.006,.008,.01],.002,.01)),[0,.01])

    def test_nearest_five_ms_on_two_ms_grid(self):
        times=np.arange(11)*.002
        chosen,error=sample_indices(times,5)
        np.testing.assert_array_equal(chosen,[0,2,5,7,10])
        self.assertAlmostEqual(error,.001)
        np.testing.assert_allclose(np.diff(times[chosen]),[.004,.006,.004,.006])

    def test_pooling_two_ms_equals_instantaneous(self):
        t=np.arange(8)*.002
        counts=np.arange(24).reshape(8,1,3)+1.
        edges,cumulative=integrate_cells(t,counts)
        pooled=integral_at(t+.001,edges,cumulative,counts)-integral_at(t-.001,edges,cumulative,counts)
        np.testing.assert_allclose(pooled/.002,counts)

    def test_cell_policies_expose_self_reference(self):
        snapshot={"types":np.array([1,2,1]),"mass":np.ones(3),
                  "vel":np.array([[0.,0.],[2.,0.],[4.,1.]]),
                  "masks":{name:np.ones(3,bool) for name in ("hopper","neck","R1")}}
        data=frame_energies(snapshot,np.array([0,0,1]),np.array([[2.,2.,0.],[1.,4.,1.]]))
        np.testing.assert_allclose(data[0,0,:,0],[1.,1.,0.,4.])
        np.testing.assert_array_equal(data[0,0,:,2],[3,2,0,2])
        np.testing.assert_array_equal(data[0,0,:,3],[3,3,3,3])

    def test_merge_duplicate_memberships(self):
        def row(key,basis,threshold):
            return {"start_s":"0.25","end_s":"0.55","boundary":"interior","end_state":"resumed",
                    "event_id":key,"threshold_tg":threshold,"basis":basis}
        [event]=deduplicate([row("d1","downward",1.),row("f2","first",2.)])
        self.assertEqual(event["by_basis"],{"downward":{1.},"first":{2.}})
        self.assertEqual(event["source_rows"],["d1","f2"])

    def test_active_exposure_assigns_both_boundaries(self):
        run=SimpleNamespace(ident="case_test",stop=1.,outcome="HORIZON")
        pauses=[{"start_s":.2,"end_s":.8}]
        rows=active_rates(run,pauses,[.1,.2,.8,.9],10.,"downward")
        self.assertEqual([r["crossings"] for r in rows],[2,2])
        self.assertAlmostEqual(sum(r["exposure_s"] for r in rows),.4)

    def test_bridge_membership_and_persistence_are_sample_based(self):
        run=SimpleNamespace(ident="test_case",diameter=1.,opening=2.)
        s={"ids":np.array([1,2]),"pos":np.array([[-.48,.1],[.48,.1]]),"time":0.,"step":0,
           "vel":np.array([[.2,0.],[-.2,0.]]),"types":np.array([1,2]),"radius":np.array([.55,.55])}
        walls=[np.array([[-1.,0.],[-1.,1.]]),np.array([[1.,0.],[1.,1.]])]
        first,state=bridge_state(run,s,np.array([[0,1]]),np.empty((0,2),int),walls,None)
        self.assertTrue(first["geometric_bridge"])
        self.assertFalse(first["magnetic_bridge"])
        self.assertAlmostEqual(first["velocity_rms_m_s"],.2)
        next_row,_=bridge_state(run,{**s,"step":1,"time":.002,"vel":np.zeros((2,2))},
                                np.array([[0,1]]),np.empty((0,2),int),walls,state)
        self.assertAlmostEqual(next_row["members_jaccard_previous"],1.)
        self.assertAlmostEqual(next_row["displacement_d"],0.)
        self.assertAlmostEqual(axial_summary([1,179])["axial_resultant"],math.cos(math.radians(2)))


if __name__=="__main__":
    unittest.main()
