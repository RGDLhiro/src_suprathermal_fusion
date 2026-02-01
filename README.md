# 非熱的核融合反応生起確率計算コード

核融合反応生成粒子による非熱的核融合反応の生起確率を計算する。

- DTプラズマおよびpB11プラズマに対応
- NES (Nuclear Elastic Scattering) + CLS (Coulomb Large-angle Scattering) による陽子の反跳を考慮

## 開発情報
- **開発期間**: 2024/11/06 ~ 2024/11/14 (S.Hirose)
- **改良**: ~ 2025/03/23

## ディレクトリ構造
```text
charged_particle
 |-- dat  : inputデータ格納（NES断面積, 核反応粒子生成時のスペクトル）→別リポジトリで管理
 |-- src  : ソースコード
      |-- aamodule.f90       : 変数の型宣言
      |-- Bosch.f90          : DT/DD/DHe3断面積計算 (H. S. Bosch and G. M. Hale, 1992)
      |-- initl.f90          : 初期設定（プラズマ組成・温度ループの外）
      |-- initl_loop.f90     : プラズマ数密度等の設定、テスト粒子種の設定（プラズマ組成・温度ループの中）
      |-- module.f90         : 定数の型宣言・定義
      |-- pBreact.f90        : pB反応断面積計算 (A. Tentori and F. Belloni, 2023; W.M. Nevins, 2000)
      |-- stpw.f90           : stopping powerの計算 (A. Zylstra et al., 2019)
      |-- test.f90           : test用ファイル（自由編集用）
      |-- comp.sh            : コンパイル用シェルスクリプト
      |-- line.sh            : ソースコード情報確認用シェルスクリプト
 |-- out  : 実行用ディレクトリ
      |-- check : 正当性確認・デバッグ用出力
      |-- dat   : ポストプロセスの計算結果
      |-- out   : 基本出力データ
      |-- tec   : tecplot用出力データ（加熱率分布）
      |-- spec  : エネルギースペクトル（生成時および現在粒子）
```

## ループ・インデックス (Loop Index)
- `ir` : プラズマ組成のループ (fp=0.5~0.9)
- `it` : イオン温度のループ
- `ip` : 処理の切り替え
  1. NES/CLSの生起確率を計算
  2. non-thermal fusionの生起確率を計算
  (共通の計算手法を用いるため、コード可読性と行数削減のためにループ化)
- `ie` : エネルギーのループ
- `ie0`: 核反応生成粒子生成時のエネルギー $E_0$ のループ（反跳イオンスペクトル計算用）
- `ier`: 反跳イオンのエネルギー $E_{\text{recoil}}$ のループ（反跳イオンスペクトル計算用）

## 読み込みデータ
- **NES断面積**
  - DT: L. Ballabio, G. Gorini and J. Kallne, Phys. Rev. E 55, 3 (1997).
  - その他: S. T. Perkins, D. E. Cullen, UCRL-50400 Vol. 15, Pt. F (LLNL, 1980).
- **核反応生成粒子スペクトル** (DT反応、pB反応ならα粒子)
  - `particlescheme_for_gene_energy` (by T.Johzaki) を使用。
  - イオン温度ごとに計算済み（粒子発生数1億個）。

## 出力ファイル
装置番号は5桁の形式 (`メイン サブ ip it`) で管理される。

| 装置番号 | ファイル名 | 内容 |
| :--- | :--- | :--- |
| 999 | `aaresult` | メイン結果 |
| `11000 + it` / `12000 + it` | `stpw_` | クーロン阻止能 [MeV/µm] |
| `50000 + kk` | `gen_energy` | 生成時のエネルギー（平均、最小、最大） |
| `60000 + kk` | `gen_spectrum` | 粒子の生成時のエネルギースペクトル |
| `60010 + kk` | `standardized..` | 規格化したエネルギースペクトル (PDF) |
| `70000 + kk` | `alive_spectrum` | 各時刻の粒子エネルギースペクトル |

※ 出力は `/out/` ディレクトリに格納される

## コード概要
### Step 0. 計算条件の設定 (`input.dat`)
1. **反跳を起こす粒子種の指定**
   - `beam_switch`: 核反応生成粒子種
   - `target_switch`: NES/CLSの相手 (= recoil粒子種)
     - 1: p, 2: d, 3: t, 5: a
   - (例) `ip=1`: α粒子(test) & 陽子(target), `ip=2`: 陽子(test) & 11B(target)
2. **プラズマの種類の指定**
   - `plasma_switch`: 1: DT, 2: DD, 3: DHe3, 4: pB (現状DTとpBのみ対応)
3. **電子温度の計算方法** (`Te_switch`)
   - 0: $T_e = T_i$
   - 1: $T_e = 0.5 T_i$
   - 2: $T_e = 0.25 T_i$
   - 3: $T_e = 0.1 T_i$
   - 4: $T_e = \min(T_i, 100\,\text{keV})$
   - 5: $T_e = \min(T_i, 50\,\text{keV})$
4. **燃料組成変更時の固定パラメータ** (`fix_switch`)
   - 0: 質量密度固定 (`rogcc_fix`)
   - 1: 圧力固定 (`pPa_fix`)
   - 2: イオン数密度固定 (`nicc_fix`)

### 計算フロー
1. **Step 1**: NESで生じる反跳陽子による non-thermal fusion 生起確率 $P_{\text{nes}}$ を算出。
2. **Step 2**: CLSで生じる反跳陽子による non-thermal fusion 生起確率 $P_{\text{cls}}$ を算出。
3. **Step 3**: 熱核融合反応1回当たりの non-thermal fusion 生起確率 $P_{\text{nonthr}}$ を算出。

## コンパイル・実行方法
初回実行前に、実行用ディレクトリ `out` を作成する。

```bash
# 実行用ディレクトリの作成（初回のみ）
mkdir -p out/check out/dat out/out out/tec out/spec

# コンパイル・実行
cd src
./comp.sh
./a.out
```

