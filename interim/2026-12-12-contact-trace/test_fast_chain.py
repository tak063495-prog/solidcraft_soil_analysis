"""Prove the two specializations agree at boundaries and on signed histories."""

import hashlib
import subprocess
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import fast_chain as fast
import numpy as np
from slip_chain import build, compile_program, invoke, program


class FastChain(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.root = Path(folder.name)
        cls.base, cls.old = build(cls.root, angular=True)
        child = cls.root / "fast"
        child.mkdir()
        cls.accel, cls.new = fast.build_fast(child)

    def test_pinned_sources(self):
        self.assertEqual(self.old, fast.REFERENCE)
        self.assertEqual(self.new, fast.EXECUTOR)
        self.assertNotEqual(self.new, self.old)
        self.assertEqual(hashlib.sha256(fast.code()).hexdigest(), self.new)
        for invalid in (program(angular=False), program(angular=True) + b" "):
            with self.assertRaisesRegex(ValueError, "angular source"):
                fast.specialize(invalid)
        with (
            patch.object(fast, "EXECUTOR", "bad"),
            self.assertRaisesRegex(ValueError, "specialized"),
        ):
            fast.build_fast(self.root)

    def test_fixed_patch_selection(self):
        from branch_integral import partition
        from verify_fast_chain import batches

        v = np.full((2, 3, 15), 10**12, object)
        with self.assertRaisesRegex(ValueError, "too few"):
            batches([v], True)
        v[:, 0, :] = 0
        v[:, 1, :] = 0
        v[0, 0, 0] = 24 * 10**11
        v[1, 1, 14] = -21 * 10**11
        roots, d = batches([v], False)
        self.assertEqual(d, 0)
        self.assertEqual(len(roots), 2)
        leaves = []
        for side in range(2):
            np.testing.assert_array_equal(roots[side][0], v[side])
            partition([v[side]], 5, leaves)
        self.assertEqual(len(leaves), 25)
        paths, offset = batches([v], True)
        self.assertEqual(offset, 5)
        self.assertEqual(len(paths), 4)
        for path, i in zip(paths, (3, 9, 15, 21), strict=True):
            np.testing.assert_array_equal(path[0], leaves[i][0])
        with self.assertRaises(ValueError):
            batches([v] * 33, True)

    def test_roots_and_matrices(self):
        extra = b"""
fn main(){
    let r=rules();
    check_rules(&r);
    for k in 0..=126 {
        let n=1i128<<k;
        for a in [n-1,n,n+1,i128::MAX-n]{
            assert_eq!(verified_root(a),a.isqrt());
        }
    }
    let mut seed=181_i128;
    for j in 0..8192 {
        seed=(seed*48271+17)%2147483647;
        let x=(seed << 31)+j;
        for v in [x*x-1,x*x,x*x+1,x*x+x,x*x+2*x,i128::MAX]{
            assert_eq!(verified_root(v),v.isqrt());
        }
        let values:V=std::array::from_fn(|k| x/(k as i128+1) * if (k+j as usize)%2==0 {1} else {-1});
        assert_eq!(mass_fast(&values),full(&values,&r));
        for (k,op) in r.children.iter().enumerate(){
            assert_eq!(restrict_fast(values,k),restrict(values,op));
            let mut out=[0;15];
            for &(i,l,w) in op{out[l]+=w*values[i];}
            assert_eq!(transpose_fast(values,k),out);
        }
    }
}
"""
        folder = self.root / "audit"
        folder.mkdir()
        exe, _ = compile_program(
            folder, fast.code().replace(b"fn main()", b"fn reference_main()") + extra
        )
        subprocess.run([exe], check=True)

    def test_history_and_limits(self):
        paths = []
        hi = 1 << 60
        for s in (0, 1, -1):
            x = np.full((3, 15), hi, object)
            x[:2] *= s
            paths.extend([[x], [x] * 32])
        rng = np.random.default_rng(1837)
        for n in (1, 3, 16, 27, 32):
            for sx, sy in ((1, -1), (-1, 1), (1, 1), (-1, -1)):
                history = []
                for j in range(n):
                    v = rng.integers(hi // 6, hi // 4, size=(3, 15)).astype(object)
                    v[0] *= sx
                    v[1] *= sy
                    history.append(v)
                paths.append(history)
        for base, last in ((1, 2), (2, 4)):
            one = invoke(self.base, paths, base, last)
            two = invoke(self.accel, paths, base, last)
            for a, b in zip(one, two, strict=True):
                self.assertEqual(a[:2], b[:2])
                np.testing.assert_array_equal(a[2], b[2])
