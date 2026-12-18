# Duet: Two-Party ML-DSA with Enrollment, Revocation and Public Key Derivation

**[Paper (PDF)](Duet.pdf)** · ePrint version to follow · **[Artifact](artifact/)**

Duet is a two-party signing protocol for ML-DSA (FIPS 204). A fixed co-signer A, e.g. a server that enforces a
signing policy, signs together with any one of the key owner's devices $B_1,\ldots,B_N$, and devices are added and
revoked over the lifetime of the key. The signatures verify under the unmodified public key with the FIPS 204
verifier, so the key can be used wherever ML-DSA is accepted.

The key is shared additively between A and the devices, and each pair $(A,B_i)$ shifts its two shares by a random
offset that only A stores.

- **Enrollment.** A new device obtains its share with the help of A and one enrolled device, and no party learns the
  share of another device.
- **Revocation.** A revokes a device alone, by erasing its offset. The shares of the other devices do not change, and
  the key stays secure if A is compromised after the revocation, although the revoked device keeps its share.
- **Derived keys.** Anyone derives further public keys from public data, as in BIP32, and every pair that signs
  under the master key can sign under each derived key.
- **Security.** We prove static unforgeability in the random oracle model against a corrupted A or any set of
  corrupted devices, from MLWE and the key-only unforgeability of ML-DSA. Security after revocation holds under
  MLWE with one offset hint, against an attacker that corrupts one device and compromises A after A has revoked it.

## Parameters for ML-DSA-44

| Quantity | Value |
|---|---|
| Signature | a standard ML-DSA-44 signature of 2,420 bytes |
| Signing | three flows once the message is chosen; an attempt succeeds with probability 0.505 |
| Communication per signature | 52 kB on average, and 25 kB without revocation |
| Enrollment | 21 kB per device |
| Hardness of the shares | 137 classical and 98 quantum bits, and 130 and 92 with one offset hint, against 148 and 108 for an ML-DSA-44 key |

## Limitations

- Security after revocation tolerates one corrupted device, revoked before A is compromised, and requires the first
  device to run key generation honestly. Unforgeability holds even if the first device is corrupted from the start.
- Enrollments run one at a time, since the first failed check of a new device freezes later enrollments. Appendix D
  removes this restriction for a number of enrollments fixed at key generation. A more expensive key generation and
  enrollment, in MPC and with zero-knowledge proofs, can remove both requirements, and we leave this to future work.
- We assume that MLWE stays hard given offset hints, and estimate its cost with the lattice estimator.
- Revocation relies on A erasing offsets and on forward-secure channels.
- Duet signatures can be told apart from the output of the FIPS 204 signer, and the derived keys of one master key
  are linkable.

## Reproducing the numbers

```
cd artifact
pip install -r requirements.txt
python3 paper_constants.py
```

`paper_constants.py` recomputes 69 constants of the paper and asserts that each printed value follows from the
computation, in about 40 seconds. The lattice estimates of Section 6.1 need Sage and the lattice estimator.
[`artifact/README.md`](artifact/README.md) gives the commands and the function that computes each number of the paper.

## Citation

The ePrint entry will replace this one once it is available.

```bibtex
@misc{Duet26,
  author       = {{Fireblocks Labs}},
  title        = {Duet: Two-Party {ML-DSA} with Enrollment, Revocation and Public Key Derivation},
  year         = {2026},
  howpublished = {\url{https://github.com/fireblocks-labs/Duet}},
}
```

## License

The scripts in [`artifact/`](artifact/) are released under the [MIT License](LICENSE).
