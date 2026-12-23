# 下現海市蜃樓數值模擬

普通物理期末專題。用分層斯涅耳定律與連續光線追跡，研究熱路面上的積水錯覺、三個目標距離，以及分層造成的數值誤差。

[閱讀 PDF 報告](report.pdf)

## 主要結果

| 球形路面的表觀距離 | 眼高 | 俯角 | 光線最低點高度 |
| ---: | ---: | ---: | ---: |
| 100 m | 0.60 m | 0.34422° | 0.04108 m |
| 1,000 m | 1.60 m | 0.09617° | 0.74361 m |
| 10,000 m | 20.00 m | 0.15956° | 0.84736 m |

案例採用 30 °C 的背景氣溫、60 °C 的近地空氣溫度，以及 0.25 m 的指數衰減尺度。距離是視線延長到路面的交點，光線最低點是實際光路的折返位置。球形路面上，眼高 1.60 m 時，10 km 的地點落在幾何地平線外。抬高至 20 m 後可在此理想模型中得到 10 km 的案例。

將分層厚度由 160 mm 縮至 1.25 mm，折返高度的絕對誤差由 65.01 mm 降至 0.62 mm。水平折返位置的誤差由 66.28 m 降至 5.03 m，中間各層厚的誤差有起伏。

## 安裝與執行

需要 Python 3.10 以上。可從 GitHub 的 **Code → Download ZIP** 下載並解壓縮，或用 Git 取得專案。已經有專案資料夾時，可以直接開啟該資料夾。

```sh
git clone https://github.com/HSUE-xi/inferior-mirage-simulation.git
cd inferior-mirage-simulation
```

在專案根目錄開啟終端機。第一次執行時建立虛擬環境並安裝相依套件。

**Windows PowerShell**

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe simulate_mirage.py --output my-results
```

**macOS 或 Linux**

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python simulate_mirage.py --output my-results
```

之後重跑只需執行最後一行。成功時，終端機會依序列出各距離案例的幾何模型、眼高與判定，並在 `my-results` 產生四張 PNG 圖和兩份 CSV。模擬計算使用固定參數，安裝完成後可離線重跑。省略 `--output` 時會寫入 `results`。比較不同設定時，可以為每次執行指定不同的輸出資料夾。

圖表的標題、座標軸和圖例使用繁體中文。程式會嘗試使用已安裝的微軟正黑體、思源黑體或蘋方。若系統找不到合適的字型，請在執行指令末尾加上 `--font "繁體中文字型檔路徑"`，指定 TTF、OTF 或 TTC 檔。

## 如何解讀輸出

| 檔案 | 內容 |
| --- | --- |
| [PDF 報告](report.pdf) | 新版公式排版、光路圖、距離條件與誤差分析 |
| [report.docx](report.docx) | 物理原理、假設、推導、結果和文獻 |
| [profile.png](results/profile.png) | 溫度與折射率的高度剖面 |
| [rays.png](results/rays.png) | 不同視線俯角、溫度梯度的光線比較 |
| [distance_cases.csv](results/distance_cases.csv) | 平面與球形路面的距離條件、折返位置與驗證量 |
| [distances.png](results/distances.png) | 三個球形路面案例的視線及光路 |
| [convergence.csv](results/convergence.csv) | 轉折高度及水平位置的分層誤差 |
| [convergence.png](results/convergence.png) | 高度誤差與半層厚上界的雙對數圖 |

在 `distance_cases.csv`，先篩選 `geometry=sphere` 且 `result=sky`，即可找到報告採用的三個球形路面案例。`apparent_m` 是視線投影到路面的位置，`turn_x_m` 是光線實際折返的水平距離，`turn_height_m` 是折返時的離地高度。CSV 的長度用公尺，俯角用度。

| 判定 | 意義 |
| --- | --- |
| `sky` | 光線避開地面，並向上離開近地層 |
| `ground` | 光線撞到地面 |
| `below_geometric_horizon` | 目標路面點落在幾何地平線外 |
| `range` | 在指定追跡範圍內，尚未確認光線離開近地層 |

在 `convergence.csv` 比較 `height_error_m` 和 `height_error_bound_m`，可核對折返高度的誤差與半層厚上界。`x_error_m` 是水平折返位置的絕對誤差，可能隨層厚起伏。對照 PDF 的表 1 和表 2，可核對距離案例和誤差數值。

## 試驗其他觀測條件

| 想改變的條件 | 在 `simulate_mirage.py` 中的設定 |
| --- | --- |
| 近地與背景空氣的溫差 | `Atmosphere.excess_k`，預設 30 K |
| 溫差隨高度衰減的尺度 | `Atmosphere.scale_m`，預設 0.25 m |
| 光路比較圖使用的俯角與溫差 | `make_figures()` 中的 `angle` 和 `excess` 序列 |
| 表觀距離、眼高及路面幾何 | `distance_cases()` 中的 `specifications` |
| 分層厚度與誤差比較 | `convergence_cases()` 中的層厚序列 |

可在同一個 Python 環境直接試跑單條光線。以下例子固定眼高 1.60 m，取預設溫度剖面和 0.48° 的俯角，會輸出 `ground`。將俯角改為 0.34° 再跑，會得到 `sky`。

```python
from math import radians
from simulate_mirage import Atmosphere, trace_ray

ray = trace_ray(Atmosphere(), eye_m=1.6, dip_rad=radians(0.48), max_x=4200)
print(ray.outcome)
```

若改動預設大氣參數，請先用單條光線確認新的設定仍存在折返。分層收斂實驗需要可比較的折返點。模型假設乾空氣、固定氣壓與沿路一致的溫度剖面，10 km 案例用於探討曲率和眼高的影響。
