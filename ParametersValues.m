%% 07.03.2023 (probably) fval~0.91
% first measurement with correct evaluation of the singles
eta_in = [0.544155911771231	0.577138683738720	0.503386985528693	0.710700999137971];
eta_out = [0.603447435339883	0.560596019760492	0.472838713318864	0.639703535301529];
nu_bs = [0.423709211513401	0.418066456678482];
%% 10.03.2023 fval~0.57 
% the evaluation stopped for some error after ~45 iterations
% comment: singles and fourfold background (as well as two-folds and three-folds) are really similar to the measured values as you can see from the
% low fval value. The visibility is quite similar to the measured one. This is a good set of parameters. In the next one I try to move the
% restrictive boundaries (0.4, 0.8 and 0.45 ) to see if it improves.
eta_in = [0.410975	0.639389	0.4	0.8];
eta_out = [0.633553	0.638745	0.497303	0.631929];
nu_bs = [0.51018	0.45];
p1 = 0.175786;
p2 = 0.172;

%% 