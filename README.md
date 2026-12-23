# 下現海市蜃樓數值模擬

普通物理期末專題。用分層斯涅耳定律與連續光線追跡，研究熱路面上的積水錯覺、三個目標距離，以及分層造成的數值誤差。

## 主要結果

| 球形路面的表觀距離 | 眼高 | 俯角 | 光線最低點高度 |
| ---: | ---: | ---: | ---: |
| 100 m | 0.60 m | 0.34422° | 0.04108 m |
| 1,000 m | 1.60 m | 0.09617° | 0.74361 m |
| 10,000 m | 20.00 m | 0.15956° | 0.84736 m |

案例採用 30 °C 的背景氣溫、60 °C 的近地空氣溫度，以及 0.25 m 的指數衰減尺度。距離是視線延長到路面的交點，光線最低點是實際光路的折返位置。球形路面上，眼高 1.60 m 時，10 km 的地點落在幾何地平線外。抬高至 20 m 後可在此理想模型中得到 10 km 的案例。

將分層厚度由 160 mm 縮至 1.25 mm，折返高度的絕對誤差由 65.01 mm 降至 0.62 mm。水平折返位置的誤差由 66.28 m 降至 5.03 m，中間各層厚的誤差有起伏。

## 重新產生圖表

需要 Python 3.10 以上。從儲存庫根目錄執行下列指令。

```sh
python -m pip install -r requirements.txt
python simulate_mirage.py --output results
```

`--output` 可指定另一個輸出目錄。程式以固定參數計算，不需要網路資料或隨機種子。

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

CSV 的長度用公尺，俯角用度。`sky` 表示光線避開地面並向上離開近地層。`below_geometric_horizon` 表示目標路面點在直視幾何地平線外。`ground` 表示光線撞到地面。`range` 表示在模擬範圍內未確認光線離開近地層。
