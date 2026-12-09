# Talk script (v6, 8 slides)

Plain spoken English, one short sentence at a time. Words in [brackets] are what to point at. Each slide ends with a short note in Chinese. Total: about 10 to 11 minutes.

## How to say the symbols

| Symbol | Say |
|---|---|
| $\hbar$ | "h-bar" |
| $\xi$ | "xi" (/zaɪ/ or /ksaɪ/) |
| $\theta$, $\phi$, $\psi$ | "theta", "phi" (/faɪ/), "psi" (/saɪ/) |
| $\omega$ | "omega" (never "w") |
| $\langle p^2\rangle$ | "the average of p squared" |
| $k/\hbar$ | "k over h-bar" |
| Floquet, Ehrenfest | "flo-KAY", "AIR-en-fest" |

## Title (20 s)

Hi everyone. My project is about the quantum kicked rotor. The short version: a quantum system can stop absorbing energy, even when the classical version of the same system is chaotic and absorbs energy forever.

> 提示：开场只说这一句结论，让大家知道最后要听到什么。

## 1. The question (1 min)

Let me start with chaos. [the plot] These are two classical runs of my system. Their starting angles differ by one part in a million. For about 13 kicks they follow the same path. Then they become completely different. That is what chaos means: tiny differences grow very fast.

Quantum mechanics is different. [the equation] Time evolution is unitary, so the overlap of two states never changes. If two states start close, they stay close. They can't fly apart like the classical runs.

So my question is: what does quantum mechanics do with a system that is chaotic classically?

> 提示：最后那个问题要停一下，慢慢说。整个报告就是在回答它。

## 2. The kicked rotor (1.5 min)

To answer it, I use the simplest system I could find. In class we solved the rigid rotor. The $\phi$ part of the spherical harmonics, $e^{im\phi}$, is a particle on a ring. It only has $L_z$. The states are $e^{im\theta}$, the angular momentum is $m\hbar$, and the energy is $m^2\hbar^2/2I$. My angle $\theta$ is the same as $\phi$ in class.

Now I kick it. [the red arrow, then the pulses] Every $T$ seconds it gets a short kick with strength $k$. The Hamiltonian is $L^2/2I$, plus $k\cos\theta$ times a train of delta functions.

Each kick changes the angular momentum by $k\sin\theta$. So the effect of a kick depends on where the rotor is when the kick comes, like pushing a swing at different moments.

One number tells us how chaotic this is: $K = kT/I$. When $K$ is large, the motion is chaotic.

> 提示：先说“课上学过的环上粒子”，再说“加上踢”。这样同学一开始就知道是课上内容的延伸。

## 3. How to read a phase plot (1.5 min)

How do we see chaos? With a phase plot. [the dots] Each dot is the angle and the momentum just before a kick, like a photo taken with a strobe light. The numbers show the first kicks: 0, 1, 2, 3, 4.

[left panel] On the left the kicks are weak, $K = 0.5$. The dots of one run land on a smooth curve. That is regular motion. Curves that go all the way across act like walls: the momentum can't get past them.

[right panel] On the right, $K = 5$. One single run fills the whole square. That is chaos. Above $K$ of about 1, the last wall breaks, so the momentum can wander as far as it wants.

> 提示：指着编号 0, 1, 2 的点讲“每踢一次拍一张照片”，大家就懂相图了。

## 4. Classical vs. quantum: the energy (1.5 min)

Now the main result. [the blue line] In blue is the classical energy, averaged over twenty thousand runs, at $K = 5$. The angle is almost random at each kick, so each kick pushes the momentum up or down at random. That is a random walk, and the energy grows linearly, forever.

[the orange line] In orange is the quantum result for the same Hamiltonian. I solve the Schrödinger equation exactly on the computer. For about 12 kicks it follows the classical curve. Then it stops. After 150 kicks the quantum energy is about ten times smaller than the classical one, and it is not growing anymore.

This is called dynamical localization. It was first seen in computer simulations by Casati and coworkers in 1979.

> 提示：这页最重要，讲慢一点。“blue is classical, orange is quantum” 一定要说出来。

## 5. Where the momentum ends up (1 min)

Where does the momentum end up? This plot shows the probability of each momentum, $L = m\hbar$, after 5000 kicks. The vertical axis is logarithmic: each tick is a factor of ten thousand.

[blue] The classical distribution is very wide, and it is still spreading. [orange] The quantum one is narrow. Its sides are straight lines on this log scale, which means the probability falls off exponentially. The width of this tent is called the localization length, $\xi$. Here it is about 45 momentum steps.

> 提示：先提醒大家纵轴是对数坐标，不然看不懂“直线”的意思。

## 6. What sets the localization length? (1.5 min)

So what sets $\xi$? Here I bring back the real parameters: $I$, $T$, $k$ and $\hbar$.

One kick changes $L$ by up to $k$. So $m$ jumps by up to $k/\hbar$ steps, in a random direction. After $n$ kicks, this random walk gives an average of $m^2$ of about one half of $(k/\hbar)^2$, times $n$.

The walk stops after roughly $\xi$ kicks. That comes from the energy-time uncertainty. At that point the spread is about $\xi$. Put the two together, and $\xi$ is about one half of $k/\hbar$, squared.

[the plot] The dots are my simulations, the dashed line is this formula, and the dots follow the line. [the circled dot] The circled dot is the case from the last two slides: $k/\hbar$ is 10, so the formula gives 50, and I measure 45.

So only the kick strength in units of $\hbar$ matters. $I$ and $T$ drop out: they only decide whether the motion is chaotic. In real units, the width in angular momentum is $k^2/2\hbar$. If $\hbar$ goes to zero, this goes to infinity: no localization, which is the classical result.

> 提示：这页回答教授的问题。最后一句“$\hbar \to 0$ 回到经典”一定要说，教授会喜欢。

## 7. Why it stops: interference (1.5 min)

Why does it stop? Because quantum particles are waves, and waves interfere.

[left] The same thing happens in a famous problem from solid-state physics. Anderson showed in 1958 that an electron in a crystal with random site energies does not spread. Its waves scatter, interfere, and cancel, so it stays near where it started.

[right] In the kicked rotor, the "sites" are the momentum steps $m$. Between kicks, each $m$ picks up a phase $\hbar T m^2/2I$. These phases jump around in a way that looks random. Mathematically it is the same problem, so the rotor gets stuck too, but in momentum instead of position. Fishman, Grempel and Prange showed this in 1982.

> 提示：左右两张图结构一样：上面是“随机的数”，下面是“停在中间”。指着说“same picture, left in position, right in momentum”。

## 8. Summary (1 min)

To summarize. Classically, the kicked rotor is chaotic, and its energy grows forever. Quantum mechanically, the energy stops growing. That is dynamical localization, and the width is about one half of $(k/\hbar)^2$. The reason is interference, the same physics as Anderson localization. And it is real: in 1995, Moore and coworkers saw it with cold atoms in a pulsed laser, and the growth stopped after about 8 kicks.

This builds directly on our class. We start from the particle on a ring and add kicks. Stationary states become Floquet states, states that only pick up a phase per kick. The Ehrenfest theorem holds only for about 12 kicks. And the energy-time uncertainty tells us when the growth stops.

Thank you. I'm happy to take questions.

> 提示：参考文献页不用讲，停在总结页回答问题。

## Likely questions

**Why can't quantum mechanics be chaotic the classical way?**
Time evolution is unitary, so the overlap of two states never changes. Two states can't separate exponentially.

**Why does the growth stop at about 12 kicks, when $\xi$ is 45?**
"Stops after about $\xi$ kicks" is only an order of magnitude. The measured stop is 0.1 to 0.3 of $\xi$.

**What is a Floquet state?**
It is like a stationary state, but for a Hamiltonian that repeats in time. After one period it comes back to itself, times a phase $e^{-i\omega}$.

**Is your numerical method an approximation?**
No. A kick multiplies $\psi(\theta)$ by a phase, and the free rotation multiplies each $m$ by a phase. An FFT switches between $\theta$ and $m$. I checked the code against exact results.

**Are there exceptions?**
Yes. If $\hbar T/I$ is a rational multiple of $4\pi$, the phases repeat, and the energy grows forever. This is called a quantum resonance. I used it as a test of my code.
