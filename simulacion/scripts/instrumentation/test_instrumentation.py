"""Analytic, synthetic, and saved-engine checks, with no LAMMPS execution."""

import math
import re
import unittest
from types import SimpleNamespace

import numpy as np

from data import TWO_D, frames
import flujo
from fuerza_dipolar_analitica import field_hat, interaction, moment_from_bond
from events import gap_analysis, interval_catalog, survival
from magnetic import Field, field_at, reconstruct
from join import probe_steps, synchronize
from plot_measurements import aggregate_tracks, force_statistics
from spatial import Region, add_pair_values, cell_velocity, contact_state, wall_bridge
from temporal import correlations, local_velocity_acf, regular_interval, spectra
from whole_flow import binned_flow


class TestFlow(unittest.TestCase):
    def test_species_and_bin_conservation(self):
        events=[{"time_s":".002","direction":"descendente","first_crossing":"True"},
                {"time_s":".012","direction":"ascendente","first_crossing":"False"},
                {"time_s":".020","direction":"descendente","first_crossing":"False"}]
        result=binned_flow(events,.023,.010)
        assert result[-1]["cumulative_first"]==1 and result[-1]["cumulative_net"]==1
        self.assertEqual(result[1]["net_crossings"],-1)
        self.assertAlmostEqual(result[-1]["net_grains_per_s"],1/.003)

    def test_synthetic_sampling_alias(self):
        raw=[(0,{1:(0,.2,0,-1)}),(1,{1:(0,-.1,0,1)}),(2,{1:(0,.2,0,1)})]
        self.assertEqual(len(flujo.detectar(raw,1.,0.,1.)),2)
        self.assertEqual(len(flujo.detectar(raw[::2],1.,0.,1.)),0)

    def test_censoring_and_active_flow(self):
        run=SimpleNamespace(stop=2.,outcome="HORIZON",metadata={},tg=.1,ident="test")
        events=[{"time_s":str(t),"direction":"descendente","first_crossing":"True","in_opening":"True"}
                for t in (.1,.2,.6)]
        rows,summary,_=gap_analysis(run,events,thresholds=(3,))
        whole=summary[0]
        self.assertEqual(whole["terminal_pauses"],1)
        self.assertEqual(whole["resolved_pauses"],1)
        self.assertAlmostEqual(whole["active_flow_per_s"]*whole["active_fraction"],whole["flow_per_s"])
        self.assertEqual(rows[3]["end_state"],"right_censored")
        self.assertEqual(interval_catalog([.2],1.,"UPPER_ESCAPE")[-1][-1],"competing")

    def test_tied_competing_risk(self):
        rows=survival([(1.,"right_censored"),(1.,"competing"),(1.,"resumed"),(2.,"resumed")])
        self.assertEqual(rows[0]["at_risk"],4)
        self.assertAlmostEqual(rows[0]["survival"],.5)
        self.assertAlmostEqual(rows[-1]["resolution_incidence"],.75)
        self.assertAlmostEqual(rows[-1]["competing_incidence"],.25)


class TestMicroscopy(unittest.TestCase):
    def test_uniform_kernel_and_cutoff(self):
        pos=np.array([[0.,0.],[.00045,.0003]])
        d,m,g,theta,bo=.000575,8e-7,9.81,1.12,9.
        result=reconstruct(pos,np.ones(2),d,m,g,.001,Field("uniform",bo,theta=theta))
        expected=interaction(np.r_[pos[0],0],np.r_[pos[1],0],moment_from_bond(bo,d,m,g),field_hat(theta))
        np.testing.assert_allclose(result["net"][0],expected.force_i_n[:2],rtol=1.e-12)
        np.testing.assert_allclose(result["net"].sum(axis=0),np.zeros(2),atol=1.e-24)
        self.assertAlmostEqual(result["energy"][0]/expected.energy_j,1.)
        self.assertEqual(reconstruct(np.array([[0.,0.],[.001,0.]]),np.ones(2),d,m,g,.001,
                                     Field("uniform",bo))["pairs"].size,0)

    def test_saved_spatial_engine(self):
        path=TWO_D/"pruebas/espacial"
        d=.0005
        m=7870.*math.pi*d**3/6
        for label,g,mark2 in (("mm_up",.1,1.),("mm_down",-.1,1.),("unequal_up",.1,.4),
                              ("unequal_down",-.1,.4),("single_up",.1,0.),("single_down",-.1,0.),
                              ("nn",-.1,0.),("uniform",0.,1.)):
            with self.subTest(case=label):
                _,atoms=next(frames(path/f"{label}.dump"))
                pt=np.column_stack((atoms["x"],atoms["y"]))
                truth=np.column_stack((atoms["fx"],atoms["fy"]))
                result=reconstruct(pt,np.where(atoms["type"]==1,1.,mark2),d,m,9.81,7.5*d,Field("spatial",10,g))
                np.testing.assert_allclose(result["net"],truth,rtol=2.e-9,atol=2.e-13)
                measured=float(re.search(r"^TEST_ENERGY\s+([\d.eE+-]+)",(path/f"{label}.log").read_text(),re.M)[1])
                value=result["energy"].sum()+result["body_energy"].sum()
                np.testing.assert_allclose(value,measured,rtol=2.e-9,atol=2.e-16)

    def test_explicit_time_derivative_and_switch(self):
        meta={"field_type":"periodic","magnetic_Bond_max":20,"field_frequency_Hz":.6,
              "field_phase_rad":.2,"field_orientation_deg":60,"theta_rate_deg_s":.4}
        pos=np.array([[0.,0.],[.0005,.0003]])
        def get(t):
            return reconstruct(pos,np.ones(2),.000575,8.e-7,9.81,.004,field_at(meta,t))
        t,h=.17,1.e-6
        fd=(get(t+h)["energy"]-get(t-h)["energy"])/(2*h)
        np.testing.assert_allclose(fd,get(t)["explicit_power"],rtol=1.e-8)
        meta["field_segments"]=[{"start_s":.2,"field_type":"none"}]
        self.assertGreater(field_at(meta,.199999).bond,0.)
        self.assertEqual(field_at(meta,.2).bond,0.)

    def test_geometric_hertz_and_half_pair(self):
        pos=np.array([[0.,0.],[.00045,0.]])
        pairs,_,force,e=contact_state(pos,np.full(2,.00025),50e6,.3)
        self.assertEqual(pairs.tolist(),[[0,1]])
        expected=(4/3)*(50e6/(2*(1-.3**2)))*math.sqrt(.000125)*(.00005**1.5)
        self.assertAlmostEqual(-force[0,0]/expected,1.)
        self.assertAlmostEqual(e[0]/(expected*.00005),.4)
        self.assertAlmostEqual(add_pair_values(2,pairs,e).sum(),e.sum())

    def test_cell_motion_and_geometric_bridge(self):
        pos=np.array([[.1,.1],[.4,.2]])
        velocity=np.array([[1.,3.],[3.,2.]])
        mass=np.array([2.,1.])
        mean,*_=cell_velocity(pos,velocity,mass,1.)
        fluctuation=velocity-mean
        np.testing.assert_allclose(np.sum(mass[:,None]*fluctuation,axis=0),0,atol=1.e-15)
        walls=np.array([[[0,0],[0,1]],[[.5,0],[.5,1]]])
        rad=np.full(2,.12)
        self.assertTrue(wall_bridge(pos,np.array([[0,1]]),walls,rad,np.ones(2,dtype=bool)))
        self.assertFalse(wall_bridge(pos,np.empty((0,2),dtype=int),walls,rad,np.ones(2,dtype=bool)))

    def test_regions_boundaries_and_surface_anchor(self):
        pos=np.array([[0.,0.],[0.,3.],[0.,9.]])
        ids=np.array([1,2,3])
        mask,area=Region("band",0,3,hopper=True).select(pos,ids,1.,2.,10.,.5)
        self.assertEqual(mask.tolist(),[True,False,False])
        self.assertEqual(area,10.5)
        mask,area=Region("track",-1,1,-1,1,anchor="tracked",ids=(3,)).select(pos,ids,1.,2.,10.,.5)
        self.assertEqual(mask.tolist(),[False,False,True])
        self.assertEqual(area,4.)


class TestTime(unittest.TestCase):
    def test_signal_and_lag(self):
        t=np.arange(200)*.01
        x=np.sin(2*math.pi*5*t)
        a=spectra(t,x,"known")
        self.assertAlmostEqual(max(a,key=lambda row:row["power_density"])["frequency_Hz"],5)
        impulse=np.eye(1,len(t),50).ravel()
        delayed=np.roll(impulse,3)
        y=correlations(t,impulse,delayed,"source","later",.1)
        self.assertAlmostEqual(max(y,key=lambda row:row["coefficient"])["lag_s"],.03)
        self.assertIsNone(regular_interval(np.array([0.,1.,3.])))

    def test_id_matching_and_lag_coverage(self):
        time=[(0.,np.array([[1.,0.],[np.nan,np.nan]])),(.1,np.array([[-1.,0.],[0.,1.]]))]
        lag=local_velocity_acf(time,"test",.1)[1]
        self.assertEqual(lag["particle_pairs"],1)
        self.assertAlmostEqual(lag["normalized_fluctuation_acf"],-1.)


class TestEventEvidence(unittest.TestCase):
    def test_reference_and_censored_probe(self):
        run=SimpleNamespace(opening_step=0,dt=.01,stop=3.,initial=100,metadata={"field_type":"none"})
        event={"event_id":"pause","is_pause":True,"basis":"downward","threshold_tg":50,
               "start_s":1.,"end_s":3.,"duration_s":2.,"end_state":"right_censored"}
        targets=probe_steps(run,[event],{"time_s":[0.,3.],"above":[50.,50.]},
                            [50],1,50,2,[.5])
        self.assertEqual(targets["pause"]["matched_active"],50)
        self.assertIsNone(targets["pause"]["after"])
        rows=[{"step":t,"time_s":t*.01,"geometric_wall_bridge":True}
              for t in (50,200,300)]
        linked=synchronize([event],targets,rows,[],1.5)
        self.assertEqual(event["structural_evidence"],"geometric_contact_bridge_candidate")
        self.assertTrue(event["matched_active_snapshot"])
        self.assertTrue(any(r["phase"]=="after" and r["sampling"]=="unavailable" for r in linked))

    def test_component_lifetime_and_force_directions(self):
        tracks=aggregate_tracks([
            {"time_s":"0","component":"a","ids":"1 2","size":"2"},
            {"time_s":"2","component":"b","ids":"1 2","size":"2"}],["0","1","2"])
        self.assertNotEqual(tracks[0]["track_id"],tracks[1]["track_id"])
        output=force_statistics([{"time_s":"0","network":"geometric_contact_elastic",
                                  "fi_x_N":"2","fi_y_N":"0","fj_x_N":"-2","fj_y_N":"0"}])
        self.assertEqual(sum(item["count_force_vectors"] for item in output),2)
        self.assertEqual(output[0]["magnitude_mean_N"],2.)


if __name__=="__main__":
    unittest.main()
