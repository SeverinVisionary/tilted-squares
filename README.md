# Tilted Squares Win: complete proof and programs

Supplement to the paper "Tilted Squares Win: The Largest Squares Covered by Seven and Eight Unit Squares" by Hanyu Yang.

**Result.** The largest square that seven unit squares can cover has side 3/2 + sqrt(2)/2, and for eight it is 1 + sqrt(2). Both best coverings, found by Trevor Green in 2000, are the only ones up to symmetry.

The paper explains the result and the idea of the proof. This repository has the rest.

## Files

- `proof/squares78-proof.pdf`: the complete proof. The LaTeX source is next to it.
- `programs/`: the programs, the data and their description, `programs/README.md`.
- `SHA256SUMS`: checksums of all files. `./check_files.sh` compares them.

## Check the computer part

Run `cd programs && ./verify.sh`. Time: about a minute. What each step needs is in `programs/README.md`.

## How this was made

The arguments, the programs and the text were produced by large language models (Claude, by Anthropic), directed by the author, and reviewed by such models. No person has checked the proof. It has not been peer reviewed.

## Licence

Everything in `programs/`: MIT. Everything else: CC BY 4.0. See `LICENSE`.
