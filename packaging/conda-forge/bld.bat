@echo on

set "CARGO_PROFILE_RELEASE_STRIP=symbols"

cargo-bundle-licenses --format yaml --output THIRDPARTY.yml
if errorlevel 1 exit /b 1

cargo install --locked --no-track --root "%LIBRARY_PREFIX%" --path crates\samx
if errorlevel 1 exit /b 1
