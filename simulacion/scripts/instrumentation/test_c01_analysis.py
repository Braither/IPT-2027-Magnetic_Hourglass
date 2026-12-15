import unittest

import numpy as np

from c01_analysis import event_catalog, flow_estimates, population_context
from c01_finalize import exact_interval, restricted_mean, weighted_survival
from events import survival


class TestC01(unittest.TestCase):
    def test_net_box_and_opposite_crossings(self):
        t=np.array([.1,.2])
        q,g=flow_estimates(np.array([0.,.15,.3]),t,np.array([1,-1]),.4,.3)
        self.assertAlmostEqual(q[1],0)
        self.assertAlmostEqual(g[1],0)

    def test_end_of_discharge_censors_next_clog(self):
        signals={"time_s":np.array([0.,.3]),"above":np.array([1200.,0.])}
        times=np.array([.1,.2,.3])
        intervals,_,avalanches,_,_=event_catalog(times,times,np.ones(3),.3,"EXHAUSTED",.01,signals,[],"downward")
        self.assertEqual(population_context(signals,[.1,.3]).tolist(),[1200,0])
        self.assertEqual(len([r for r in intervals if r["boundary"]=="interior"]),2)
        a=[r for r in avalanches if r["threshold_tg"]==50]
        self.assertEqual(len(a),1)
        self.assertTrue(a[0]["right_censored"])
        self.assertEqual(a[0]["size"],3)

    def test_terminal_gap_stays_right_censored(self):
        signals={"time_s":np.array([0.]),"above":np.array([1200.])}
        t=np.array([.1,.2])
        _,pauses,_,_,_=event_catalog(t,t,np.ones(2),2.,"HORIZON",.01,signals,[],"downward")
        final=next(p for p in pauses if p["threshold_tg"]==50)
        self.assertEqual(final["end_state"],"right_censored")
        self.assertIsNone(final["sustained"])

    def test_censored_kaplan_meier_and_equal_run_weights(self):
        risk=survival([(2.,"resumed"),(4.,"right_censored")])
        self.assertAlmostEqual(restricted_mean(risk,3.),2.5)
        self.assertIsNone(restricted_mean(risk,5.))
        self.assertAlmostEqual(weighted_survival([[1,1,1],[3]],np.array([2]))[0],.5)
        self.assertGreater(exact_interval(0,5)[1],.5)
