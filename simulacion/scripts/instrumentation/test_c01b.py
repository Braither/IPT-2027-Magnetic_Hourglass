import unittest
import numpy as np
import pandas as pd
from c01b import beverloo, capped_mean, decomposition, fit_model


class TestC01b(unittest.TestCase):
    def test_both_fits_recover_parameters(self):
        x=np.arange(3.5,6,.25)
        for method in ("direct","linearized"):
            fit=fit_model(x,beverloo(x,.91,1.25,.00765),.00765,method)
            np.testing.assert_allclose(fit,[.91,1.25],rtol=1e-6)

    def test_reference_discrete_restricted_mean(self):
        count=np.array([306,363,784,1200,1200])
        c=np.array([False,False,False,True,True])
        self.assertAlmostEqual(capped_mean(count,c,200)[0],200)
        self.assertAlmostEqual(capped_mean(count,c,1200)[0],770.6)

    def test_censored_tail_gives_bounds(self):
        mean,lower,upper,_=capped_mean(np.array([2,3]),np.array([False,True]),5)
        self.assertTrue(np.isnan(mean))
        self.assertEqual((lower,upper),(2.5,3.5))

    def test_endpoints_and_net_return(self):
        r=pd.DataFrame([dict(run_id="r",D_over_d=4,seed=1,first=2,down=2,net=1,tg_s=.01,flow_exposure_s=.5)])
        p=pd.DataFrame([dict(run_id="r",basis="downward",threshold_tg=10,start_s=.1,end_s=.3)])
        x=pd.DataFrame([dict(run_id="r",time_s=t,direction=d,first_crossing=i)
                        for t,d,i in ((.1,"descendente",1),(.2,"ascendente",0),(.3,"descendente",1))])
        z=decomposition(r,p,x).query("basis=='net' and threshold_tg==10 and rule=='full'").iloc[0]
        self.assertAlmostEqual(z.active_fraction,.6)
        self.assertAlmostEqual(z.total,z.active*z.active_fraction)
        self.assertEqual(z.paused_signed_crossings,-1)
        self.assertEqual(len(decomposition(r,p,x)),42)
