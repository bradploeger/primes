# primes

Finds the first billion primes with a multithreaded, segmented Sieve of
Eratosthenes using mod-30 wheel factorization.

```
make
./primes                      # prime #1000000000 = 22801763489
./primes 1000000 --print out.txt
```

Options: `[N]` number of primes (default 1e9), `--threads T`,
`--segment KB` (default 256), `--print FILE` (`-` for stdout) to write all N
primes one per line. Writing all 1e9 primes produces ~11.4 GB of text.

## How it works

- **Wheel (mod 30):** only numbers coprime to 2, 3, 5 are stored — one byte
  per 30 integers, one bit per residue {1, 7, 11, 13, 17, 19, 23, 29}.
- **Wheel-driven crossing off:** each sieving prime `p` only strikes `p*q`
  with `q` coprime to 30, using precomputed byte steps and bit masks; the 8
  strikes per wheel turn are unrolled.
- **Pre-sieve:** multiples of 7, 11, 13, 17 are removed by copying a
  17017-byte repeating pattern.
- **Segmented + parallel:** cache-sized segments handed out to threads via an
  atomic counter; per-segment popcounts locate the N-th prime, then only that
  segment is re-sieved and scanned.

Sieving to 2.28e10 takes ~1.7 s on 4 cores (~6.5 s single-threaded) on a
2.8 GHz Xeon.

## Manifesto

I build every project by the principles in my personal manifesto on privacy, freedom, transparency and authenticity. I publish this code in the open so anyone can read, check and build on it. Read the full text in [MANIFESTO.md](MANIFESTO.md) or at [bradploeger.com/manifesto](https://bradploeger.com/manifesto/).
