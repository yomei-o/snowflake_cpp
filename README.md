# ❄ 雪結晶シミュレーション — 小林モデル (C++ / WASM)

**日本語** | [English](README.en.md)

中央の小さな氷の核から、過冷却と六方晶の異方性だけで **6 本腕の雪結晶（樹枝状結晶）が自発的に成長**する物理シミュレーションです。
**計算コアはすべて C++**（フェーズフィールド法）で、WebAssembly にコンパイルしてブラウザで動きます。JavaScript は UI と canvas 転送だけを担当します。

R. Kobayashi, *"Modeling and numerical simulations of dendritic crystal growth"*, Physica D **63** (1993) 410-423.

<p align="center">
  <img src="preview.png" width="300" alt="生成された雪結晶">
</p>

## 🎮 オンラインデモ

[▶ デモを開く](https://yomei-o.github.io/snow_wasm/)

[▶ デモを開く](https://yomei-o.github.io/snowflake_cpp/wasmdist/)

スライダーで異方性・過冷却などを変えながら、結晶が育つ様子をリアルタイムで観察できます。

## 💡 仕組み

位相場 `phi`（0 = 液相/水蒸気、1 = 固相/氷）と無次元温度 `T` を連立で時間発展させます:

```
tau · ∂phi/∂t = ε² · ∇²phi
              + ∂/∂y( ε·ε' · ∂phi/∂x ) − ∂/∂x( ε·ε' · ∂phi/∂y )   ← 異方性の交差項
              + phi(1−phi)(phi − 1/2 + m)                          ← 二重井戸ポテンシャル
      ∂T/∂t = ∇²T + K · ∂phi/∂t                                    ← 潜熱の放出
       m(T) = (α/π) · arctan( γ·(T_eq − T) )                        ← 過冷却による駆動力
```

異方性（J 回対称、雪は J=6 の六方晶）:

```
ε(θ)  = ε̄ · (1 + δ·cos(J·(θ − θ₀)))
ε'(θ) = −ε̄ · J · δ · sin(J·(θ − θ₀))     θ = atan2(∂phi/∂y, ∂phi/∂x)
```

- 周期境界・単純中心差分・5 点ラプラシアン。`phi` はあえてクリップせず、分岐（側枝）を残します。
- 界面が動くと潜熱が放出されて周囲の温度が上がり、成長が抑制される — この競合が枝分かれ（樹枝状構造）を生みます。
- 結果は matplotlib の `bone` カラーマップで RGBA バッファに描画し、canvas へ転送します。

## 🎛 調整できるパラメータ

| 記号 | 意味 | 効果 |
|------|------|------|
| `J`  | 対称性 | 6=雪（六方晶）、4=正方デンドライト など |
| `α`  | 駆動力（過冷却） | 高いほど側枝が多く細かい |
| `δ`  | 異方性強度 | 小さめだと針状で細い |
| `K`  | 潜熱係数 | 高いほど枝が細く分離する |
| `ε̄` | 界面エネルギー | 小さいほど幹が細く繊細に |
| `θ₀` | 異方性の基準角 | 結晶全体の向き |
| `N`  | 格子サイズ | 大きいほど細かい構造を解像（重い）|

デモでは δ / K / α / θ₀ / ε̄ は**即時反映**、J と N の変更は自動でリセットします。

## 🛠 ビルド

[Emscripten](https://emscripten.org/) が必要です。

```bash
# EMSDK のパスを環境変数で指定（既定: /c/prog/emsdk/emsdk）
EMSDK=/path/to/emsdk ./build_wasm_snow.sh
```

`wasmdist/`（`snow.js` + `snow.wasm` + `index.html`）が生成されます。HTTP 経由で開いてください（`file://` 不可）。

## 📁 ファイル構成

| ファイル | 役割 |
|---------|------|
| `wasm_snow.cpp` | フェーズフィールド計算コア＋パラメータ API（C++、依存なし）|
| `build_wasm_snow.sh` | Emscripten ビルドスクリプト |
| `wasmdist/` | ビルド済みデモ一式（`snow.js` / `snow.wasm` / `index.html`）|
| `preview.png` | 生成例のスクリーンショット |

## 📝 ライセンス / 注意

- コードはオリジナルです。
- 元になった小林モデルの論文は上記のとおり。JS/コンソール（PNG 出力）版は [snow2](https://github.com/yomei-o/yomei-o.github.io/tree/main/snow2) にあります。
