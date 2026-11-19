function soleq = equilibrate(varargin)
% Uses initial conditions defined in DF and runs to equilibrium
%
%% Input arguments
% VARARGIN{1,1} = PAR
% VARARGIN{1,2} = ELECTRONIC_ONLY
% ELECTRONIC_ONLY:
% 0 = runs full equilibrate protocol
% 1 = skips ion equilibration
%
%% LICENSE
% Copyright (C) 2020  Philip Calado, Ilario Gelmetti, and Piers R. F. Barnes
% Imperial College London
% This program is free software: you can redistribute it and/or modify
% it under the terms of the GNU Affero General Public License as published
% by the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.
%
%% Start code
if length(varargin) == 1
    par = varargin{1,1};
end

tic;    % Start stopwatch
%% Initial arguments
% Setting sol.u = 0 enables a parameters structure to be read into
% DF but indicates that the initial conditions should be the
% analytical solutions
sol.u = 0;

% Store the original parameter set
par_origin = par;
% Start with zero SRH recombination
par.SRHset = 0;
% Radiative rec could initially be set to zero in addition if required
par.radset = 1;
% Switch off volumetric surface recombination check
par.vsr_check = 0;

%% General initial parameters
% Set applied bias to zero
par.V_fun_type = 'constant';
par.V_fun_arg(1) = 0;

% Set light intensities to zero
par.int1 = 0;
par.int2 = 0;
par.g1_fun_type = 'constant';
par.g2_fun_type = 'constant';

% Time mesh
par.tmesh_type = 2;
par.tpoints = 200;

% Series resistance
par.Rs = 0;

%% Switch off mobilities
par.mobset = 0;

%% Initial solution with zero mobility
disp('Initial solution, zero mobility')
sol = df(sol, par);
disp('Complete')

% Switch on mobilities
par.mobset = 1;
par.radset = 1;
par.SRHset = 1;

% Characteristic diffusion time
t_diff = (par.dcum0(end)^2)/(2*par.kB*par.T*min(min(par.mu_n), min(par.mu_p)));
par.tmax = 100*t_diff;
par.t0 = par.tmax/1e6;

%% Solution with mobility switched on
disp('Solution with mobility switched on')
sol = df(sol, par);

all_stable = verifyStabilization(sol.u, sol.t, 0.7);

% loop to check electrons have reached stable config- if not accelerate ions by
% order of mag
j = 1;

while any(all_stable) == 0
    disp(['increasing equilibration time, tmax = ', num2str(par.tmax*10^j)]);

    par.tmax = 10*par.tmax;
    par.t0 = par.tmax/1e6;

    sol = df(sol, par);

    all_stable = verifyStabilization(sol.u, sol.t, 0.7);
end

soleq.el = sol;
% Manually check final section of solution for VSR self-consitency
sol_ic = extract_IC(soleq.el, [soleq.el.t(end)*0.7, soleq.el.t(end)]);
compare_rec_flux(sol_ic, par.RelTol_vsr, par.AbsTol_vsr, 0);
% Switch VSR check on for future use
soleq.el.par.vsr_check = par_origin.vsr_check;

disp('Electronic carrier equilibration complete')
disp('EQUILIBRATION COMPLETE')
toc

end
