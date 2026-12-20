Get-CimInstance Win32_Process -Filter "Name='MATLAB.exe'" | Where-Object { $_.CommandLine -like '*nested_grid_results*' } | ForEach-Object { Stop-Process -Id $_.ProcessId -Force }
