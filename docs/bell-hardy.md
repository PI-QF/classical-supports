# A quantum violation with all sixteen observed events present

The recorded variables are $X,Y,A,B$. Two independent fair coins supply $X$ to Alice and $Y$ to Bob. An independent source distributes two qubits to Alice and Bob. In the classical comparison, this source can carry an arbitrary shared latent value, and each party receives its own observed setting. All probabilities below refer to the joint observations $(x,y,a,b)$ and include the probability of the settings.

The pure state is $(|00\rangle-|01\rangle-|10\rangle)/\sqrt{3}$. At setting zero each party measures in the $|+\rangle,|-\rangle$ basis; at setting one it uses the computational basis. The first ray denotes outcome zero. Squared amplitudes give 13 positive joint probabilities. The only zeros are 0100, 1000 and 1111. The success event 0000 has probability $1/48$. For example, in units of $1/48$ the complete table is

| $xy$ | $ab=00$ | $ab=01$ | $ab=10$ | $ab=11$ |
| --- | ---: | ---: | ---: | ---: |
| 00 | 1 | 1 | 1 | 9 |
| 01 | 0 | 2 | 8 | 2 |
| 10 | 0 | 8 | 2 | 2 |
| 11 | 4 | 4 | 4 | 0 |

The generic anchor search, given this support and a two-anchor limit, selects 0000 and 1100. Its replayed refutation yields

$$
p_{0000}p_{1100}\le p_{0100}+p_{1000}+p_{1111}.
$$

The pure state's violation is $1/576$. Replace the state by $(1-e)|\psi\rangle\langle\psi|+eI_4/4$ and keep the same coin sources and measurements. The sixteen joint probabilities become $(1-e)p_{xyab}+e/16$. The left side minus the right side is $(4-425e-2e^2)/2304$. Its unique root in $[0,1]$ is $(\sqrt{180657}-425)/4$, between $0.0094$ and $0.0095$. Every positive noise fraction below that root gives a full-support quantum distribution with a strict violation. For $e=1/128$ its smallest atom is $1/2048$.

The search uses the ideal support. The exact validity proof checks all classical response tables, so the same inequality applies after the three ideal zeros become positive.

From the repository root, replay the saved proof and calculate the exact Born probabilities with the standard library. To repeat discovery with PySAT installed, add `--discover`. The script requests the readable witness goal and searches for a full-event refutation with at most two anchors.

```sh
python -S -m examples.bell_hardy
python -m examples.bell_hardy --discover
```

[Graph and support](../examples/bell-hardy.json) · [Born model and replay](../examples/bell_hardy.py) · [Anchor proof](../examples/receipts/bell-hardy-anchor.json) · [Hardy's argument](https://doi.org/10.1103/PhysRevLett.71.1665)
