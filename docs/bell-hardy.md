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

The pure state's violation is $1/576$. Pricing the order-two orbit search on the Born probabilities gives a different inequality. Multiplying the stored unit-budget inequality by four gives

$$
p_{0000}P(X=1,Y=1)\le P(X=0)p_{1000}+p_{0100}P(Y=0)+p_{1111}.
$$

Now replace the state by $(1-e)|\psi\rangle\langle\psi|+eI_4/4$ and keep the same coin sources and measurements. The sixteen joint probabilities become $(1-e)p_{xyab}+e/16$. In the stored normalization the left side minus the right side is $(1-22e)/768$. Every $0<e<1/22$ therefore gives a **full-support quantum distribution** that violates the extracted classical inequality. At $e=1/32$ its smallest atom is $1/512$ and its violation is $5/12288$. The case used to search has the ideal Hardy zeros. The validity proof checks every deterministic classical response table and consequently also applies when those events have positive probability. This noise threshold is for the displayed witness.

From the repository root, replay the saved proofs and calculate the exact Born probabilities with the standard library. To repeat discovery, install the package with its `witness` extra and add `--discover`.

```sh
python -S -m examples.bell_hardy
python -m examples.bell_hardy --discover
```

[Graph and support](../examples/bell-hardy.json) · [Born model and replay](../examples/bell_hardy.py) · [Anchor proof](../examples/receipts/bell-hardy-anchor.json) · [Orbit proof](../examples/receipts/bell-hardy-orbit.json) · [Hardy's argument](https://doi.org/10.1103/PhysRevLett.71.1665)
