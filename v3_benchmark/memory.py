"""Small systematic (3,6) regular LDPC memory baseline. No security role."""

import numpy as np


class Memory:
    def __init__(self, seed=10007, width=1020):
        rng = np.random.default_rng(seed)
        self.width = width
        # each of three layers partitions the word into parity checks of size six
        self.checks = np.vstack([rng.permutation(width).reshape(-1, 6) for _ in range(3)])
        self.adj = np.argsort(self.checks.ravel()).reshape(width, 3) // 6
        h = np.zeros((len(self.checks), width), dtype=np.uint8)
        h[np.arange(len(h))[:, None], self.checks] = 1
        # select information coordinates and prepare the systematic encoder
        piv = []
        r = 0
        for i in range(width):
            found = np.flatnonzero(h[r:, i])
            if not len(found):
                continue
            j = r + found[0]
            h[[r, j]] = h[[j, r]]
            other = np.flatnonzero(h[:, i])
            other = other[other != r]
            h[other] ^= h[r]
            piv.append(i)
            r += 1
        self.par = np.array(piv)
        self.data = np.setdiff1d(np.arange(width), self.par)
        self.gen = h[:r, self.data].T.copy()

    def encode(self, bits):
        k = len(self.data)
        pad = np.pad(bits, (0, -len(bits) % k)).reshape(-1, k)
        code = np.zeros((len(pad), self.width), np.uint8)
        code[:, self.data] = pad
        code[:, self.par] = (pad @ self.gen) % 2
        return code

    def syndrome(self, code):
        return np.bitwise_xor.reduce(code[:, self.checks], axis=2)

    def refresh(self, code):
        for _ in range(3):
            check = self.syndrome(code)
            if not check.any():
                break
            update = check[:, self.adj].all(axis=2)
            if not update.any():
                break
            code ^= update

    def test(self):
        rng = np.random.default_rng(10)
        word = self.encode(rng.integers(0, 2, 3000, dtype=np.uint8))
        assert not self.syndrome(word).any()
        # verify that an error-only simulation and an encoded payload agree
        e = (rng.random(word.shape) < .02).astype(np.uint8)
        noisy = word ^ e
        self.refresh(noisy)
        self.refresh(e)
        assert np.array_equal(noisy, word ^ e)

    def errors(self, nbits, q, ticks, rng):
        # the syndrome of a valid codeword plus noise equals that of the noise
        # alone. replay one fault trace for all payloads for a paired comparison.
        shape = ((nbits + len(self.data) - 1) // len(self.data), self.width)
        raw = np.zeros(shape, np.uint8)
        repaired = raw.copy()
        for _ in range(ticks):
            count = rng.binomial(raw.size, q)
            if count:
                hit = rng.choice(raw.size, count, replace=False)
                raw.flat[hit] ^= 1
                repaired.flat[hit] ^= 1
            if repaired.any():
                self.refresh(repaired)
        return [a[:, self.data].ravel()[:nbits] for a in (raw, repaired)]
