# ❄ Snowflake simulation — Kobayashi model (C++ / WASM)

[日本語](README.md) | **English**

A physics simulation where a **6-armed snowflake (dendritic crystal) grows on its own** from a tiny ice seed, driven purely by supercooling and hexagonal anisotropy.
The **compute core is entirely C++** (a phase-field method) compiled to WebAssembly; JavaScript only handles the UI and canvas blit.

R. Kobayashi, *"Modeling and numerical simulations of dendritic crystal growth"*, Physica D **63** (1993) 410-423.

<p align="center">
  <img src="preview.png" width="300" alt="generated snowflake">
</p>

## 🎮 Live demo

[▶ Open the demo](https://yomei-o.github.io/snow_wasm/snowflake_cpp/wasmdist/)

Tweak anisotropy, supercooling and more with the sliders and watch the crystal grow in real time.

## 💡 How it works

It time-evolves a phase field `phi` (0 = liquid/vapor, 1 = solid/ice) coupled to a dimensionless temperature `T`:

```
tau · ∂phi/∂t = ε² · ∇²phi
              + ∂/∂y( ε·ε' · ∂phi/∂x ) − ∂/∂x( ε·ε' · ∂phi/∂y )   ← anisotropy cross term
              + phi(1−phi)(phi − 1/2 + m)                          ← double-well potential
      ∂T/∂t = ∇²T + K · ∂phi/∂t                                    ← latent heat release
       m(T) = (α/π) · arctan( γ·(T_eq − T) )                        ← driving force from supercooling
```

Anisotropy (J-fold; snow is the J=6 hexagonal case):

```
ε(θ)  = ε̄ · (1 + δ·cos(J·(θ − θ₀)))
ε'(θ) = −ε̄ · J · δ · sin(J·(θ − θ₀))     θ = atan2(∂phi/∂y, ∂phi/∂x)
```

- Periodic boundaries, plain central differences, 5-point Laplacian. `phi` is intentionally not clipped so branching (side arms) survives.
- As the interface moves it releases latent heat, warming its surroundings and suppressing growth — this competition is what produces the branched, dendritic structure.
- The result is drawn into an RGBA buffer with matplotlib's `bone` colormap and blitted to the canvas.

## 🎛 Adjustable parameters

| Symbol | Meaning | Effect |
|--------|---------|--------|
| `J`  | symmetry | 6 = snow (hexagonal), 4 = square dendrite, … |
| `α`  | driving force (supercooling) | higher → more, finer side branches |
| `δ`  | anisotropy strength | smaller → needle-like and thin |
| `K`  | latent-heat coefficient | higher → thinner, more separated branches |
| `ε̄` | interface energy | smaller → thinner, more delicate trunk |
| `θ₀` | anisotropy base angle | overall orientation |
| `N`  | grid size | larger resolves finer structure (heavier) |

In the demo δ / K / α / θ₀ / ε̄ apply **live**; changing J or N auto-resets.

## 🛠 Build

Requires [Emscripten](https://emscripten.org/).

```bash
# Point EMSDK at your install (default: /c/prog/emsdk/emsdk)
EMSDK=/path/to/emsdk ./build_wasm_snow.sh
```

This produces `wasmdist/` (`snow.js` + `snow.wasm` + `index.html`). Serve over HTTP (not `file://`).

## 📁 Layout

| File | Role |
|------|------|
| `wasm_snow.cpp` | Phase-field compute core + parameter API (C++, no dependencies) |
| `build_wasm_snow.sh` | Emscripten build script |
| `wasmdist/` | Prebuilt demo bundle (`snow.js` / `snow.wasm` / `index.html`) |
| `preview.png` | Screenshot of a generated crystal |

## 📝 License / note

- The code is original.
- See the paper above for the Kobayashi model. The JS / console (PNG-output) versions live in [snow2](https://github.com/yomei-o/yomei-o.github.io/tree/main/snow2).
