# RietVLM 1.0

**[下载 Windows 完整包（x64）](https://github.com/dls-sdl/RietVLM/releases/download/v1.0.0/RietVLM_1.0.0_Windows_x64.zip)**

RietVLM 是基于 GSAS-II 的 Windows 粉末 XRD 单谱 Rietveld 精修工具。输入一条衍射谱和 1–8 个已知物相的 CIF，即可运行日常定量或高级结构精修。软件可离线完成数值精修，也可接入支持图像输入的服务进行 VLM 辅助审查。

## 下载和运行

将下载的 ZIP 完整解压到可写文件夹，双击 `RietVLM.exe`。完整包包含 Python 3.13.16、GSAS-II 和所需依赖。首次启动会在解压位置初始化运行时。版本说明与校验文件见 [v1.0.0 发布页](https://github.com/dls-sdl/RietVLM/releases/tag/v1.0.0)。

下载包内的 `使用说明.html` 可离线打开。在线版见[用户说明书](docs/用户说明书.md)，涵盖支持的谱图、仪器设置、VLM 配置、结果解读和常见问题。

## 三相实测演示 · PG_0104

PG_0104 使用实测 XRDML 谱和 Ag、Ag₂O、BaCO₃ 三份已知物相 CIF。报告中保留模型的 **Rwp 为 5.6412%**。本次运行的数值精修收敛，物理检查通过，最终审图未完成，结果待复核。

**[下载 PG_0104 三相示例包](https://github.com/dls-sdl/RietVLM/releases/download/v1.0.0/RietVLM_PG_0104_Demo.zip)** · [查看输入、操作步骤和数据出处](examples/PG_0104/README.md)

解压后打开 `report/report.html` 查看完整报告。试跑时导入 `inputs/PG_0104.xrdml` 和同目录内的三份 CIF。

![PG_0104 的 RietVLM HTML 报告截图，展示 5.6412% 的 Rwp、三相质量分数及带布拉格反射标记的拟合与差谱](examples/PG_0104/report-preview.png)

## 从源码运行与构建

在可运行 `GSASIIscriptable` 的 Windows GSAS-II Python 环境中安装界面依赖。`GSASII_SOURCE` 指向包含 `GSASII` 包的目录。发行包的固定版本见 `packaging/runtime-win-x64.lock`。

```powershell
$env:GSASII_SOURCE = 'C:\GSASII\GSAS-II'
$env:GSASII_PYTHON = 'C:\GSASII\python.exe'
& $env:GSASII_PYTHON -m pip install -r requirements-ui.txt
& $env:GSASII_PYTHON desktop.py
```

完整包构建需要由运行时锁文件创建的 Windows x64 Conda 环境、`conda-pack==0.9.2`、GSAS-II 源码与对应的原生代码版本。运行 `python packaging/build_portable.py --help` 查看准备目录和打包参数。HTML 预览依赖可通过 `python -m pip install --no-compile --target _embedded_html -r requirements-ui.txt` 装入构建目录。

## 第三方组件

发行包的 `third_party/` 包含 GSAS-II 许可、对应源码及其他依赖声明。引用 GSAS-II 时可使用 Toby & Von Dreele, *Journal of Applied Crystallography* 46 (2013), 544–549。[论文](https://doi.org/10.1107/S0021889813003531)

This product includes software produced by UChicago Argonne, LLC under Contract No. DE-AC02-06CH11357 with the Department of Energy.
