# From a support obstruction to a probability inequality

A support lists the outcomes that can occur. An observed distribution gives their probabilities. To turn an impossible classical support into a noise-tolerant test, choose a positive event on named source draws, prove that it forces one or more observable conclusions, and take expectations. The resulting inequality holds for **every** classical distribution on the graph. The outcomes used to find it can acquire positive probability in the experiment.

## Independent bits

Suppose $A(X)$ and $B(Y)$ have independent sources, and the proposed support is $00,11$. Draw the two complete events on independent runs. Keep only $A(X_0)=0$ from the first and $B(Y_1)=1$ from the second. These two facts already give the outcome $01$ on the recombined world $(X_0,Y_1)$. Therefore

$$p_A(0)p_B(1)\le p_{AB}(01).$$

For classical independent bits the two sides are equal. For the target assigning mass $1/2$ to each diagonal event they are $1/4$ and zero. Mixing that target with a fraction $e$ of uniform noise leaves a gap of $(1-e)/4$. The search can equivalently return the inequality for $10$.

~~~sh
classical-supports witness examples/independent-bits.json -o bits.json
classical-supports explain examples/independent-bits.json bits.json
~~~

## A response with an observed parent

In the instrumental graph, $A$ reads the independently generated setting $X$ and the shared source $U$. The device $B$ reads $A$ and $U$. Consider two runs with the same value of $U$. If they produce the same $A$, the two outputs of $B$ must agree. If their $A$ values differ, both outputs of $B$ remain possible.

The proof branches on an unknown parent value and checks every possible outcome. A leaf identifies either a charged conclusion or a contradiction at identical direct inputs. On the uniform distribution supported on $000,101$ in $X,A,B$ order, the generated tree has gap $1/4$. Its conclusions are priced at their unconditional probabilities. Conditioning on the path could correlate sources that were originally independent. [Instrumental case](../examples/instrumental.json)

~~~sh
classical-supports witness examples/instrumental.json -o instrument.json
classical-supports explain examples/instrumental.json instrument.json
~~~

## Triangle W and the readable tree

The triangle graph has independent sources $X$ for $AB$, $Y$ for $BC$ and $Z$ for $AC$. The W support is $100,010,001$. Retain the one-valued output from each of three independent runs. Name these outputs $P=A(X_a,Z_a)$, $Q=B(X_b,Y_b)$ and $R=C(Y_c,Z_c)$. The root event $P=Q=R=1$ has probability $p_A(1)p_B(1)p_C(1)$.

Now recombine three draws into a central triangle with outputs $D=A(X_a,Z_c)$, $E=B(X_a,Y_b)$ and $F=C(Y_b,Z_c)$. The following split covers every way the root can hold.

| Branch condition | Forced conclusion | Probability charged |
| --- | --- | --- |
| $D=1$ | $D=R=Q=1$ | $p_{AC}(11)p_B(1)$ |
| $D=0,E=1$ | $E=P=R=1$ | $p_{AB}(11)p_C(1)$ |
| $D=E=0,F=1$ | $F=Q=P=1$ | $p_{BC}(11)p_A(1)$ |
| $D=E=F=0$ | $D=E=F=0$ | $p_{ABC}(000)$ |

In the first row $D,R$ share $Z_c$ exactly as an observed $AC$ pair would. The already known output $Q$ uses independent draws and can be added to the conclusion. Its factor makes the charged probability smaller. Summing the four prices bounds the root. At $10\%$ white noise the gap is $33/8000$. [Wolfe, Spekkens and Fritz, Example 6 and Eqs. (40)–(43), (63)–(64)](https://arxiv.org/abs/1609.00672)

## Four W noise tolerances

Let $P_e=(1-e)W+eU$, with $W$ uniform on the three support events and $U$ uniform on all eight outcomes. For an inequality define $g(e)$ as its left side minus its right side at $P_e$. The first zero of $g$ ends the interval of strict violation starting at $e=0$.

| Search and proof | Exact gap $g(e)$ | First zero |
| --- | --- | ---: |
| Full-event anchor guarantee | $((1-e)/3+e/8)^3-19e/32$ | 5.60496% |
| Readable projected tree | $(e^3-21e^2-69e+8)/216$ | 11.21355% |
| Fractional, single placement | $(2e^3-15e^2-138e+16)/432$ | 11.45378% |
| Fractional, pooled placements | $(8e^3+75e^2-336e+64)/1728$ | 19.95542% |

The full-anchor guarantee keeps the three complete W outcomes and optimizes the guaranteed charge on forbidden complete outcomes. Antecedent relaxation changes the left side to the product of the three one-party marginals. With this root, the readable proof charges a whole unit for each of four conclusions. A fractional proof can split a unit of charge across several simultaneously true conclusions. Pooling counts several copies of the root and conclusions on the same deterministic assignment. Each copy has the same observable probability as its representative. [How the fractional proof is checked](covers.md)

From the repository root, install the optional optimizer and generate all four receipts. Each fractional run examines one proposed root and its first layout, a complete 12-site grid with two labels at each source.

~~~sh
python -m pip install -e '.[witness]'
W=examples/triangle-w.json
classical-supports witness "$W" --goal anchor_guarantee -o full.json
classical-supports witness "$W" --goal readable -o tree.json
classical-supports witness "$W" --goal white_noise --placements single \
    --noise-levels 113/1000 --max-roots 1 --max-layouts 1 -o single.json
classical-supports witness "$W" --goal white_noise --placements pooled \
    --noise-levels 19/100 --max-roots 1 --max-layouts 1 -o pooled.json
classical-supports verify "$W" pooled.json
~~~

The two noise levels supply distributions at which to fit the coefficients. The first zero of each resulting polynomial is computed independently. The same calculation works on any of the saved inequalities.

~~~python
import json
from fractions import Fraction
from pathlib import Path
from classical_supports import Case, noise_crossing, verify

case = Case.from_json(Path("examples/triangle-w.json").read_text())
for name in ("full", "tree", "single", "pooled"):
    receipt = json.loads(Path(name + ".json").read_text())
    assert verify(case, receipt)
    cross = noise_crossing(case, receipt["inequality"])
    low, high = map(Fraction, cross["interval"])
    print(name, f"{100 * float((low + high)/2):.5f}%")
~~~

## A quantum violation with all outcomes present

In the Bell example independent fair coins select settings $X,Y$. A shared source sends one qubit to each party. On the state $(|00\rangle-|01\rangle-|10\rangle)/\sqrt{3}$, setting zero uses the plus/minus basis and setting one the computational basis. Output zero labels the first ray. The resulting joint distribution in $X,Y,A,B$ order has zeros $0100,1000,1111$.

A two-anchor refutation gives $p_{0000}p_{1100}\le p_{0100}+p_{1000}+p_{1111}$. The left side is $(1/48)(1/12)=1/576$. Replacing a fraction $e$ of the state by the maximally mixed state gives gap $(4-425e-2e^2)/2304$. At $e=1/128$ every one of the sixteen outcomes has positive mass and the inequality is still violated. The script evaluates the actual Born probabilities, including the independent settings. [Measurements, probability table and exact noisy check](bell-hardy.md)

~~~sh
classical-supports witness examples/bell-hardy.json --from-refutation \
    --max-anchors 2 -o hardy.json
classical-supports verify examples/bell-hardy.json hardy.json
python -m examples.bell_hardy --discover
~~~
