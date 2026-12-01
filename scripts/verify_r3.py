"""R3 finite audits. Run with python -B and assertions enabled."""
from concurrent.futures import ProcessPoolExecutor
import subprocess
import sys
from pathlib import Path

from probe_small_cases import ramsey
import verify_r2


def cycle_audit(p, m, w):
    h = p - 1
    outside = w - 2*h
    assert h >= 4 and w - 2*m >= 3*h - 1
    assert 2*h - 2 >= 2*m and (2*h - 2) - (h - 1) == h - 1
    assert outside - (h - 1) >= 2*m and 2*(h + 1) - 2*h >= 2
    assert 2 + (2*h - 1) + 1 == 2 + 2*h == 2*p
    assert h + 1 - 2 >= 1 and outside - (h - 1) - 1 >= m
    if w >= 4*h - 3:
        assert w + 1 - (h - 1) >= 3*h - 1
        # All c-dependent lower bounds are worst at largest c.
        c = 2*h - 3
        assert w - c >= 2*h and c - (h - 1) <= h - 2
        assert h - 1 >= m and w - c - (h + 1) >= m
        f = c - (outside - m + 1)
        assert f <= min(m - 1, h - m - 3)
        assert 2*f <= h and h + 1 - f >= 2
        assert outside - m + 1 - h >= m


def forest_audit(n, m, p, w):
    h = p - 1
    k = 2*(p - n - 1)
    if n > p - 2 or k > min(n, m + 1):
        return
    side = w - (h - 2) + 1
    used = k + n + 1
    assert used == 2*p - n - 1 and used + n + 1 == 2*p
    assert side >= 2*p + 2*m and side - used >= n + m
    q = side - k
    assert side - 2 >= 2*p + m - 2 and q >= 2*p + m - 1
    assert q >= n + p and 3*k <= 2*p
    assert q - 2*(k - 1) >= 2*p - m - 1 >= p + 2
    assert ramsey(n, m, p) - (2*p + n + m - 1) >= p + m
    assert n + 1 >= m + 1 and n + m - 1 >= n >= m


def covered(p, m, n):
    return ((n >= 2*p - 3 or 2*m + p >= 2*p - 3)
            and 2*(p - n - 1) <= min(n, m + 1)) or (m == 2 and n <= p - 1)


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    scripts = Path(__file__).resolve().parent
    with ProcessPoolExecutor(max_workers=4) as pool:
        batches = [pool.submit(verify_r2.arithmetic_slice, range(start, 81, 4))
                   for start in range(4, 8)]
        subprocess.run([sys.executable, "-B", str(scripts / "verify_r1.py")], check=True)
        verify_r2.independent_witnesses()
        verify_r2.broom_checks()
        verify_r2.arithmetic([job.result() for job in batches])
    subprocess.run([sys.executable, "-B", str(scripts / "probe_small_cases.py"), "--r3"],
                   check=True)
    count = 0
    for p in range(5, 101):
        for m in range(2, p - 2):
            for n in sorted(set(range(m, 2*p + 3)) | {3*p, 10*p}):
                w = ramsey(n, m, p) - n - 3
                cycle_audit(p, m, w)
                forest_audit(n, m, p, w)
                assert (w >= 4*(p - 1) - 3) == (max(n, 2*m + p) >= 2*p - 3)
                if n >= p - 1 and max(n, 2*m + p) >= 2*p - 2:
                    assert covered(p, m, n)
                if p <= 7 and m == 2:
                    assert covered(p, m, n)
                count += 1
    assert not covered(7, 3, 3) and all(covered(7, 3, n) for n in (4, 5))
    assert not covered(8, 2, 8) and covered(8, 2, 13)
    print(f"PASS: {count:,} R3 grid triples; cycle and forest bounds, range interfaces.")


if __name__ == "__main__":
    main()
