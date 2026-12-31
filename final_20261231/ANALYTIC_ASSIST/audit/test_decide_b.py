"""Static algebra fixtures only. No simulated or archived physical movies."""
import json
import itertools
import math
import unittest
from decide_b import COUNT, WEIGHTS, decide, threshold, witness

class Stub:
    def __init__(self,*values):
        self.it=iter(values)
    def random(self):
        return next(self.it)

class Check(unittest.TestCase):
    def test_weights(self):
        for u,w,k in zip((12,21,48),(-.115,-.195,-.92),WEIGHTS):
            target = .004*w*(81-2*u)/(math.exp(-.004*u)-math.exp(-.004*(81-u)))
            self.assertAlmostEqual(k,target,13)
    def test_all_legs(self):
        for i in range(3):
            movie=[[[0,0] for j in range(3)] for t in range(5)]
            movie[0][(i+1)%3]=[1,2]
            movie[0][(i+2)%3]=[-2,3]
            movie[1][i]=[4,-1]
            answer=WEIGHTS[i]*((1+2j)*(-2+3j)*(4-1j)).real/4
            self.assertAlmostEqual(witness(movie),answer)
            self.assertAlmostEqual(witness(movie[::-1]),-answer)
    def test_dither(self):
        self.assertAlmostEqual(threshold(Stub(.5,.77,.1)),-math.pi/58)
        self.assertAlmostEqual(threshold(Stub(.75,.99,.5,.25,.99)),math.pi/58)
    def test_bad_input(self):
        for sample in [[], [None]*5, [[[0,1]]*2]*5, [[[1,math.inf]]*3]*5]:
            with self.assertRaises(ValueError):
                witness(sample)
        with self.assertRaises(ValueError):
            decide([])
    def test_count_and_sign(self):
        movie=[[[0,0] for j in range(3)] for t in range(5)]
        movie[0][0]=movie[0][1]=movie[1][2]=[1,0]
        for fixture,label in [(movie,"reverse"),(movie[::-1],"forward")]:
            result=decide(itertools.repeat(json.dumps(fixture),COUNT), Stub(.5,.1,.9))
            self.assertEqual(result["direction"],label)
            self.assertEqual(result["n"],COUNT)

if __name__=="__main__":
    unittest.main()

