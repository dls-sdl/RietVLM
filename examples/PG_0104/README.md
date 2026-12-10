# PG_0104 三相实测演示

## 查看结果

解压示例包，在浏览器打开 `report/report.html`。图、表、CIF 和补充数据使用相对路径，保留 `report/` 里的完整目录结构即可离线浏览。[下载三相示例包](https://github.com/dls-sdl/RietVLM/releases/download/v1.0.0/RietVLM_PG_0104_Demo.zip)

这份报告的保留模型 Rwp 为 **5.6412%**。数值精修收敛，物理检查通过，最终审图未完成，结果待复核。质量分数在三份输入 CIF 对应的晶相间归一化。

| 晶相 | 质量分数 |
| --- | ---: |
| Ag | 17.9050 wt.% |
| Ag₂O | 6.6740 wt.% |
| BaCO₃ | 75.4210 wt.% |

## 试跑输入

1. 在 RietVLM 中导入 [`inputs/PG_0104.xrdml`](inputs/PG_0104.xrdml)。这是第 1 条扫描，共 8,301 个观测点。
2. 依次导入 [`Ag_mp-124.cif`](inputs/Ag_mp-124.cif)、[`Ag2O_mp-353.cif`](inputs/Ag2O_mp-353.cif)、[`BaCO3_mp-5504.cif`](inputs/BaCO3_mp-5504.cif)。
3. 仪器参数留空，软件使用 XRDML 波长和默认峰形。若只想离线试跑，选择「日常定量」。报告所记录的这次运行选择了「高级结构精修」，并启用了 VLM 增强审查和最终审图。视觉接口异常后继续执行了本地精修，保留了原子坐标和共享 Uiso 的初值。
4. 点击「开始精修」，在「结果报告」中检查拟合、差谱与物相含量。运行设置和每步保留或回退的依据可在完整报告中查看。

## 数据出处

- XRDML 来自 Lauren Walters、Matthew McDermott、Rendy Bernardus、Yuxing Fei 和 Gerbrand Ceder 的 *Precursor Genome*（Zenodo，2026）。原始文件来自 `raw_scans.zip`，在示例中改名为 `PG_0104.xrdml`，文件内容与数据集原文件一致。数据许可为 CC BY 4.0。[数据集](https://doi.org/10.5281/zenodo.21285546)
- 三份起始 CIF 来自 Materials Project 的 `mp-124`、`mp-353` 和 `mp-5504`，已标准化为常规晶胞。数据许可为 CC BY 4.0。[Ag](https://materialsproject.org/materials/mp-124) · [Ag₂O](https://materialsproject.org/materials/mp-353) · [BaCO₃](https://materialsproject.org/materials/mp-5504) · [许可文本](https://creativecommons.org/licenses/by/4.0/)
