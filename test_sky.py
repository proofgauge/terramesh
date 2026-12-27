"""Offline numerical and rendering regression tests. Run via python3 -m unittest."""
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
import numpy as np
import compare
from orbit import midnight, at, star_field, direction
from radiance import Sky, event_factor, illuminate, write_hdr
from room import render_room

BASE=midnight('0030-04-07')-35.2/360


class Astronomy(unittest.TestCase):
    def test_julian(self):
        self.assertEqual(midnight('2000-01-01'),2451544.5)
        self.assertEqual(midnight('0030-04-07'),1732111.5)
        self.assertEqual(midnight('1582-10-15')-midnight('1582-10-04'),1)
        self.assertEqual(midnight('0100-03-01')-midnight('0100-02-28'),2)
        for invalid in ['1582-10-10','0000-01-01','1800-02-29','0015-13-04']:
            with self.assertRaises(ValueError):
                midnight(invalid)

    def test_reference(self):
        with tempfile.TemporaryDirectory() as directory:
            maximum=compare.check(Path(directory)/'angles.csv')
            self.assertLessEqual(max(maximum.values()),.2)

    def test_axes(self):
        for az,want in [(0,[0,0,1]),(90,[1,0,0]),(270,[-1,0,0])]:
            np.testing.assert_allclose(direction(az,0),want,atol=1.e-9)
        for h in (0,6,12,18):
            sky=at(BASE+h/24,31.8,35.2)
            for key in ('sun','moon'):
                obj=sky[key]
                np.testing.assert_allclose(direction(obj['az_deg'],obj['alt_deg']),obj['toward'],atol=1.e-9)

    def test_stars(self):
        stars=star_field(BASE,31.8,35.2)
        self.assertGreater(len(stars),3000)
        self.assertTrue(np.all(np.diff(stars[:,3])>=0))
        self.assertTrue(np.all(stars[:,1]>0))
        np.testing.assert_allclose(np.linalg.norm(stars[:,:3],axis=1),1,atol=1.e-9)
        # One sidereal day brings a fixed star back close to its first position.
        next_day=star_field(BASE+.997269568,31.8,35.2)
        common,a,b=np.intersect1d(stars[:,5],next_day[:,5],return_indices=True)
        self.assertGreater(len(common),3000)
        self.assertLess(np.max(np.linalg.norm(stars[a,:3]-next_day[b,:3],axis=1)),.0001)

    def test_phase(self):
        full=at(BASE,31.8,35.2)['moon']
        dark=at(BASE+14,31.8,35.2)['moon']
        self.assertGreater(full['lit_fraction'],.94)
        self.assertLess(dark['lit_fraction'],.10)
        self.assertLess(dark['alt_deg'],0)


class Light(unittest.TestCase):
    def test_integral(self):
        # A uniform hemisphere of unit luminance contributes pi lux horizontally.
        np.testing.assert_allclose(illuminate(np.ones((512,1024,3),'f')),np.pi,rtol=1.e-5)

    def test_rgbe(self):
        # Decode via a second implementation including literals of length 128.
        ref=np.geomspace(1.e-6,2.e5,384*192).reshape(192,384,1)*np.array([.45,1.,.87])
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'probe.hdr'
            write_hdr(path,ref)
            raw=subprocess.check_output(['ffmpeg','-v','error','-threads','1','-i',str(path),
                '-pix_fmt','gbrpf32le','-threads','1','-f','rawvideo','-'])
        test=np.frombuffer(raw,'<f4').reshape(3,192,384)[[2,0,1]].transpose(1,2,0)
        self.assertLess(np.max(np.abs(test-ref)/ref.max(axis=2,keepdims=True)),1/128+.00001)

    def test_event(self):
        a=np.array([event_factor(t,10.5) for t in np.linspace(10.5,13.5,181)])
        self.assertAlmostEqual(a[0],1.)
        self.assertAlmostEqual(a[-1],1.)
        self.assertTrue(np.all(np.diff(a[:91])<0))
        self.assertTrue(np.all(np.diff(a[90:])>0))
        with Sky(BASE+.5,31.8,35.2) as s,Sky(BASE+.5,31.8,35.2,attenuation=a[90]) as dim:
            self.assertEqual(s.info['sun']['diameter_deg'],dim.info['sun']['diameter_deg'])
            np.testing.assert_allclose(s.sun*a[90],dim.sun,rtol=1.e-5)
            np.testing.assert_allclose(s.info['sun']['beam_rgb'],dim.info['sun']['beam_rgb'],atol=1.e-6)

    def test_room(self):
        light=[]
        for hour in (0,12):
            with Sky(BASE+hour/24,31.8,35.2) as s:
                dome=s.draw(256,128,None,16,False)
                info=s.integrate(dome)
                json.dumps(info,allow_nan=False)
                light.append(info['total_horizontal_lux'])
                image,stats=render_room(s,dome,320,208)
                if hour==0:
                    ratio=stats['view_srgb_y_median']/stats['wall_srgb_y_median']
                    self.assertTrue(1<ratio<1.50)
                    self.assertLess(stats['view_srgb_y_p95'],65)
                    night=np.asarray(image).mean(axis=(0,1))
                    self.assertGreater(night[2],night[0])
        self.assertGreater(light[1]/light[0],1.e5)

    def test_clouds(self):
        def render(seed,sec):
            with Sky(BASE+.5,31.8,35.2,cloud=.52,seed=seed,seconds=sec) as s:
                return s.draw(176,96,(221,32,80),16)
        a=render(5,0)
        self.assertTrue(np.array_equal(a,render(5,0)))
        self.assertGreater(np.mean(np.abs(a-render(4,0)))/a.mean(),.05)
        change=np.mean(np.abs(a-render(5,1/24)))/a.mean()
        self.assertTrue(0<change<.02)

    def test_output_axis(self):
        with Sky(BASE+.5,31.8,35.2,cloud=0) as s:
            w=360
            dome=s.draw(w,w//2,None,8,False)
            for i,j in [(20,50),(215,39),(311,80)]:
                # Pixel centres in the environment agree with perspective rays.
                view=(360*(i+.5)/w-180,90-360*(j+.5)/w,75)
                expected=s.draw(1,1,view,8,False)[0,0]
                np.testing.assert_allclose(dome[j,i],expected,rtol=.0002)


if __name__=='__main__':
    unittest.main()
