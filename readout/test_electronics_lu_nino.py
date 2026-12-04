"""Fast unit gates for the Lu NINO front end (no waveform libraries or jobs)."""

import math
import unittest

import electronics_lu_nino as lu
from electronics_reference import DT_NS, np


class ElectronicsLuNinoTests(unittest.TestCase):
    def test_measured_knots_midpoint_and_bounds(self):
        for ext, expected in zip(lu.REXT_GRID_OHM,lu.Z_IN_SE_GRID_OHM):
            np.testing.assert_array_equal(lu.zin_single_ohm(lu.V_SE_GRID_MV,ext),expected)
        np.testing.assert_array_equal(lu.zin_single_ohm([10,100],1),[35,44])
        np.testing.assert_array_equal(lu.zin_single_ohm([10,100],20),[41.7,63.6])
        self.assertAlmostEqual(float(lu.zin_single_ohm(15.,25.)),50.3)
        self.assertAlmostEqual(float(lu.zin_single_ohm(110.,50.)),202.5)
        self.assertEqual(float(lu.zin_single_ohm(1.e9,50.)),300.)
        np.testing.assert_array_equal(lu.zin_diff_ohm([-20,0,20],1),[70,68,70])
        for rext in (.999,50.001,float("inf"),float("nan")):
            with self.assertRaises(ValueError):
                lu.zin_single_ohm(20.,rext)

    def test_loading_matches_independent_bracket(self):
        reference = np.r_[-1.e5,-999.,-155.,-80.,-21.,-1.,-1.e-13,0.,1.e-13,1.,21.,80.,155.,999.,1.e5]
        for resistance in (43., 100., 200., math.inf):
            for ext in (1.,20.,28.,35.,50.):
                answer = lu.solve_loading(reference,resistance,rext_ohm=ext,amp_scale=1.1)
                rdet = 30.8
                vth = 1.1*reference*(1.+rdet*(.01+1./resistance))
                lo,hi = np.zeros(len(reference)),np.abs(vth)
                for _ in range(64):
                    guess = .5*(lo+hi)
                    target = guess+rdet*(guess/lu.zin_diff_ohm(guess,ext)+guess/resistance)
                    inside = target < abs(vth)
                    lo,hi = np.where(inside,guess,lo),np.where(inside,hi,guess)
                np.testing.assert_allclose(answer["v_port_mV"],np.copysign(.5*(lo+hi),vth),rtol=1.2e-10,atol=1e-25)
                measured = 1000.*answer["v_port_mV"]/lu.zin_diff_ohm(answer["v_port_mV"],ext)
                np.testing.assert_array_equal(answer["i_nino_uA"], measured)
                self.assertGreater(answer["se_above_100mV_samples"],0)
                self.assertGreater(answer["se_capped_samples"],0)
                self.assertLess(answer["max_relative_residual"],1.e-10)
        for resistance in (0.,-1.,float("nan"),-float("inf")):
            with self.assertRaises(ValueError):
                lu.solve_loading(reference,resistance)

    def test_lc_does_not_anticipate_and_has_unity_dc(self):
        for L,C in ((0.,0.), (15.,0.), (0.,3.), (15.,3.)):
            pulse=np.zeros((2,1024))
            pulse[:,150] = (1., -1.)
            time=lu.filter_parasitic(pulse,L,C,50.)
            self.assertTrue(np.all(time[:,:150] == 0.))
            self.assertGreater(float(np.linalg.norm(time[:,150:])),0.)
            steady=lu.filter_parasitic(np.ones((2,4096)),L,C,50.)
            np.testing.assert_allclose(steady[:,-1],1.,rtol=0.,atol=1.e-10)
            b,a=lu.parasitic_coefficients(L,C,50.)
            self.assertLess(abs(math.fsum(b)/math.fsum(a)-1.),1.e-10)

    def test_charge_threshold_and_tot_curve(self):
        np.testing.assert_array_equal(lu.base_tot_ns(lu.Q_TOT_GRID_FC),lu.TOT_LU_NS)
        np.testing.assert_array_equal(lu.base_tot_ns([-1.,1.e6]),[5.,15.5])
        self.assertEqual(float(lu.q_th_fC(100.)),16.)
        self.assertAlmostEqual(lu.base_tot_ns(math.sqrt(200.*400.)),11.)
        np.testing.assert_allclose(lu.reflection_tot_ns(400.,[1.999,2.,2.001]),
                                   [12.5,12.5,12.501],rtol=0.,atol=1.e-13)

    def test_first_retrigger_cluster_and_censored_edges(self):
        w=np.zeros((5,800))
        w[0,100:120]=2.
        w[0,200:210]=2.
        w[0,600:610]=2.     # Outside the first retriggered cluster.
        w[1,:20]=2.         # Left-censored pulse.
        w[2,700:]=2.        # Right-censored pulse.
        w[4,100:110]=2.
        hit,lead,analog,digital,left,right,analog_right=lu._crossings(w,1.,9.25)
        np.testing.assert_array_equal(hit,[True,True,True,False,True])
        np.testing.assert_array_equal(left,[False,True,False,False,False])
        np.testing.assert_array_equal(right,[False,False,True,False,False])
        np.testing.assert_array_equal(analog_right,[False,False,True,False,False])
        self.assertAlmostEqual(lead[0],99.5*DT_NS)
        self.assertAlmostEqual(analog[0],110.*DT_NS)
        self.assertAlmostEqual(digital[0],9.25+100.*DT_NS)
        self.assertTrue(np.isnan(analog[[1,3]]).all())
        self.assertAlmostEqual(analog[2],(799.-699.5)*DT_NS)
        self.assertAlmostEqual(digital[2],9.25)
        self.assertAlmostEqual(analog[4],10.*DT_NS)

    def test_frontend_retains_digital_over_window_and_analog_right_touch(self):
        wave=np.zeros((1,9,2,800))
        wave[0,0,0,120:301]=10.   # Lead at 3 ns and a clipped-free 4.5 ns analog pulse.
        wave[0,0,1,680:]=10.      # Analog first cluster remains high at the final sample.
        wave[0,1,0,:40]=10.       # The true leading edge lies before the sampled window.
        wave[0,1,1,40:60]=10.
        wave[0,1,1,790:]=10.      # Later analog cluster touches right; first is already complete.
        threshold=float(lu.solve_loading([10.],200.)["i_nino_uA"][0])
        for mode in ("lu_saturation","linear_stretch"):
            info=lu.frontend(np,wave,200.,[5],threshold_uA=threshold,noise_uA=0.,jitter_ps=0.,
                             tau_ns=.0001,tot_mode=mode,stretch_ns=18.)
            load=info["metadata"]["loading"]
            self.assertEqual(load["analog_right_touch_n"],1)
            self.assertEqual(load["digital_tot_over_window_n"],2)
            self.assertEqual(int(info["analog_right_touch"].sum()),1)
            self.assertTrue(info["analog_right_touch"][0,0,1])
            self.assertFalse(info["analog_right_touch"][0,1,1])
            self.assertEqual(int(info["digital_tot_over_window"].sum()),2)
            self.assertTrue(info["digital_tot_over_window"][0,0].all())
            hit=info["threshold_hit"]
            self.assertEqual(int(hit.sum()),4)
            self.assertTrue(info["tot_valid"][0,0].all())
            self.assertAlmostEqual(info["leading_ns"][0,0,0],3.)
            self.assertAlmostEqual(info["tot_ns"][0,0,0],18.)
            self.assertAlmostEqual(info["analog_width_ns"][0,0,1],(799.-680.)*DT_NS)
            self.assertTrue(info["right_censored"][0,0].all())
            self.assertTrue(info["left_censored"][0,1,0])
            self.assertTrue(np.isnan(info["leading_ns"][0,1,0]))
            self.assertTrue(np.isnan(info["tot_ns"][0,1,0]))
            self.assertFalse(info["tot_valid"][0,1,0])
            self.assertTrue(info["tot_valid"][0,1,1])
            self.assertFalse(info["right_censored"][0,1,1])

    def test_integrated_frontend_partition_independent_jitter_and_noise(self):
        waves=np.zeros((3,9,2,800))
        ids=np.array([5,8,23],dtype="<u8")
        waves[:,2,:,100:124]=1.
        waves[1,4,:,110:130]=2.
        a=lu.frontend(np,waves,200.,ids)
        b=lu.frontend(np,waves[1:2],200.,ids[1:2])
        for name in ("leading_ns","tot_ns","I_pk_uA","Q_in_fC","threshold_hit","tot_valid","analog_width_ns"):
            self.assertEqual(a[name][1:2].tobytes(),b[name].tobytes())
        self.assertTrue(a["threshold_hit"][:,2].all())
        self.assertTrue(a["tot_valid"][:,2].all())
        self.assertFalse(a["metadata"]["charge_threshold_applied"])
        high=lu.frontend(np,waves,200.,ids,rext_ohm=50.,noise_uA=0.,jitter_ps=0.)
        self.assertGreater(high["metadata"]["tau_eff_ns"],a["metadata"]["tau_eff_ns"])
        self.assertLess(high["metadata"]["loading"]["max_relative_residual"],1.e-10)
        q_blocked=lu.frontend(np,waves,200.,ids,noise_uA=0.,jitter_ps=0.,v_th_mV=1.e5)
        self.assertTrue(q_blocked["current_threshold_hit"][:,2].all())
        self.assertFalse(q_blocked["threshold_hit"].any())
        self.assertTrue(np.isnan(q_blocked["tot_ns"]).all())
        self.assertTrue(q_blocked["metadata"]["charge_threshold_applied"])
        alt=lu.frontend(np,waves,200.,ids,noise_uA=0.,jitter_ps=0.,tot_mode="linear_stretch")
        self.assertTrue((alt["tot_ns"][:,2]>=9.25).all())
        with self.assertRaises(ValueError):
            lu.frontend(np,waves,200.,ids,tot_mode="anything")


if __name__ == "__main__":
    unittest.main()
