import math
import unittest
from flujo import detectar, cinemática, caudal, intervalos


class TestFlujo(unittest.TestCase):
    def test_crossings_return_and_several_particles(self):
        frames = [(0, {1:(0,1,0,-2),2:(0,1,0,-2),3:(0,1,0,0)}),
                  (1, {1:(0,-1,0,-2),2:(0,-1,0,-2),3:(0,1,0,0)}),
                  (2, {1:(0,1,0,2),2:(0,-2,0,-2),3:(0,1,0,0)}),
                  (3, {1:(0,-1,0,-2),2:(0,-3,0,-2),3:(0,1,0,0)})]
        e = detectar(frames, 1, 0, 2, {1:1,2:0}, 0.5)
        one = [x for x in e if x['particle_id']==1]
        self.assertEqual([x['direction'] for x in one], ['descendente','ascendente','descendente'])
        self.assertEqual([x['previous_crossings'] for x in one], [0,1,2])
        self.assertEqual(sum(x['first_crossing'] for x in e),2)
        self.assertEqual(e[0]['time_s'],.5)
        self.assertEqual(e[0]['magnetic_mark'],1)

    def test_acceleration_interpolation_and_refinement(self):
        # y = 0.002 - t^2, exact crossing sqrt(.002), v = -2t.
        root = math.sqrt(.002)
        errors = []
        for dt in (.01,.005,.002,.001):
            frames = [(i,{1:(0,.002-(i*dt)**2,0,-2*i*dt)}) for i in range(101)]
            event = detectar(frames,dt,0,1)[0]
            errors.append(abs(event['time_s']-root))
            self.assertAlmostEqual(event['vy_m_s'], -2*event['time_s'])
        self.assertLess(errors[-1],errors[0])

    def test_zero_velocity_and_kinematics(self):
        e = [dict(first_crossing=True,time_s=.1,vx_m_s=3,vy_m_s=-4),
             dict(first_crossing=True,time_s=.2,vx_m_s=0,vy_m_s=-2)]
        r = cinemática(e,0,1)
        self.assertAlmostEqual(r['Q_count'],r['v_h']*r['lambda_eff'])
        self.assertAlmostEqual(r['rms_total'],math.sqrt(14.5))
        e[0]['vy_m_s']=0
        self.assertIsNone(cinemática(e,0,1)['v_h'])

    def test_flow_windows_and_intervals(self):
        self.assertEqual(caudal([.1,.2,.3], .3,.2, causal=True), 10)
        self.assertEqual(len(intervalos([.3,.1,.2])),2)
        self.assertGreater(caudal([.2],.3,.1,kernel=True),0)

    def test_missing_frame_rejected_and_missing_id_not_interpolated(self):
        frames = [(0,{1:(0,1,0,-1)}),(1,{}),(2,{1:(0,-1,0,-1)})]
        self.assertEqual(detectar(frames,1,0,2,pasos_registro=1), [])
        with self.assertRaisesRegex(ValueError, 'Frame ausente'):
            detectar([frames[0],frames[2]],1,0,2,pasos_registro=1)

    def test_plane_and_invisible_return(self):
        frames = [(0,{1:(0,1,0,-1)}),(1,{1:(0,0,0,-1)}),
                  (2,{1:(0,0,0,0)}),(3,{1:(0,1,0,1)})]
        e = detectar(frames,1,0,2)
        self.assertEqual([x['direction'] for x in e], ['descendente','ascendente'])
        # Igual signo en los extremos no revela un descenso y retorno intermedios.
        self.assertEqual(detectar([(0,{1:(0,1,0,-1)}),(2,{1:(0,1,0,1)})],1,0,2),[])

    def test_boundary_slow_and_wall(self):
        frames=[(0,{1:(.999,1e-12,0,-1e-12)}),(1,{1:(.999,-1e-12,0,-1e-12)})]
        e=detectar(frames,1,0,2,diametro=.5)
        self.assertTrue(e[0]['in_opening'])
        self.assertFalse(e[0]['vertical_edge_clearance'])
        self.assertEqual(cinemática(e,.5,1)['n'],1)
        self.assertEqual(cinemática(e,0,.5)['n'],0)
        self.assertEqual(caudal([0.,.5,1.],.5,1.),2)

    def test_nonmonotonic_steps(self):
        with self.assertRaises(ValueError):
            detectar([(0,{}),(0,{})],1,0,2)


if __name__ == '__main__': unittest.main()
