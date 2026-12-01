@echo off
chcp 65001 >nul
setlocal
cd /d "%~dp0"

echo ============================================================================
echo   SolventDatabase Stage 5 - 锂金属电池电解液溶剂数据库与筛选工作台
echo ============================================================================

if not exist ".venv\Scripts\python.exe" (
    echo [错误] 未找到项目虚拟环境解释器: .venv\Scripts\python.exe
    echo 请先在项目根目录创建虚拟环境并安装 requirements.txt 依赖。
    pause
    exit /b 1
)

if not exist "app.py" (
    echo [错误] 未找到 Streamlit 入口文件: app.py
    echo 请确认当前目录为 SolventDatabase 项目根目录。
    pause
    exit /b 1
)

echo [启动] 正在使用项目虚拟环境启动本地网页工作台...
".venv\Scripts\python.exe" -m streamlit run "app.py"

if errorlevel 1 (
    echo.
    echo [错误] Streamlit 工作台启动异常退出，请检查上方终端日志或确认已安装 streamlit。
    pause
    exit /b 1
)

endlocal
