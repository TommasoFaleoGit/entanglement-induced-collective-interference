function build_mex()
% BUILD_MEX  Compile the C/C++ MEX accelerators used by this codebase.
%   Run once after cloning the repository. Requires a configured MATLAB MEX
%   compiler (run `mex -setup` first if needed). Output binaries are placed
%   next to the source files inside the Functions/ directory.
%
%   See also TestVChooseKO.

    here = fileparts(mfilename('fullpath'));

    fprintf('Building VChooseKO...\n');
    mex('-O', fullfile(here, 'VChooseKO.c'), '-outdir', here);

    fprintf('Building cumsumall...\n');
    mex('-O', fullfile(here, 'cumsumall.cpp'), '-outdir', here);

    fprintf('Done. Run TestVChooseKO to verify VChooseKO.\n');
end
