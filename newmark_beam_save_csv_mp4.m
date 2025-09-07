% newmark_beam_save_csv_mp4.m
% Self-contained: FEM assembly, eigen, Rayleigh damping, Newmark integration,
% saves mid-node time history to CSV and writes beam animation to MP4.
clear; close all; clc;
fprintf('newmark_beam_save_csv_mp4: FEM + Newmark + CSV + MP4\n\n');

%% ---------------- USER PARAMETERS ----------------
L   = 5.0;            % length (m)
E   = 200e9;          % Young's modulus (Pa)
I   = 1e-4;           % second moment (m^4)
A   = 1e-2;           % cross-sectional area (m^2)
rho = 7800;           % density (kg/m^3)

nElem = 20;           % number of beam elements
nNode = nElem + 1;
Le = L / nElem;
ndof = 2 * nNode;

% load & simulation
P0 = 1000;            % peak dynamic load (N)
t_pulse = 0.1;        % pulse duration (s)
P_static = 0;         % static load (N)
t_end = 3.0;          % simulation time (s)

% time step selection options
mode_of_interest = 2; % which mode to resolve
points_per_period = 20;

% animation / video options
animateFlag = true;
videoFilename = 'beam_motion.mp4';
videoFrameRate = 20;  % frames per second for mp4
maxFramesDesired = 200; % aim to produce ~this many frames (adjust)

% CSV output name
csvFilename = 'time_history_midnode.csv';

%% ---------------- BUILD K and M ----------------
K = zeros(ndof, ndof);
M = zeros(ndof, ndof);

for e = 1:nElem
    k_e = (E*I) / (Le^3) * [12,    6*Le,   -12,    6*Le;
                           6*Le, 4*Le^2, -6*Le,  2*Le^2;
                           -12,  -6*Le,  12,    -6*Le;
                           6*Le, 2*Le^2, -6*Le,  4*Le^2];
    m_e = (rho*A*Le)/420 * [156,    22*Le,  54,    -13*Le;
                            22*Le, 4*Le^2, 13*Le, -3*Le^2;
                            54,     13*Le, 156,    -22*Le;
                            -13*Le,-3*Le^2,-22*Le, 4*Le^2];
    n1 = e; n2 = e+1;
    ID = [2*(n1-1)+1, 2*(n1-1)+2, 2*(n2-1)+1, 2*(n2-1)+2];
    K(ID,ID) = K(ID,ID) + k_e;
    M(ID,ID) = M(ID,ID) + m_e;
end

%% ---------------- BOUNDARY CONDITIONS (pinned-pinned) ----------------
fixedDofs = [1, 2*(nNode-1)+1];   % vertical DOFs at first and last nodes
allDofs = 1:ndof;
freeDofs = setdiff(allDofs, fixedDofs);

Kred = K(freeDofs, freeDofs);
Mred = M(freeDofs, freeDofs);

%% ---------------- EIGENPROBLEM (modal data) ----------------
[Phi, Dmat] = eig(Kred, Mred);
eigvals = diag(Dmat); eigvals(eigvals<0)=0;
omega_all = sqrt(eigvals);
[omega_sorted, ~] = sort(omega_all);
freq_sorted = omega_sorted / (2*pi);

fprintf('Modal frequencies (first 6, Hz):\n');
for i = 1:min(6, length(freq_sorted))
    fprintf(' mode %d: %.6f\n', i, freq_sorted(i));
end

%% ---------------- RAYLEIGH damping (modes 1 & 2) ----------------
zeta1 = 0.05; zeta2 = 0.09;
omega1 = omega_sorted(1); omega2 = omega_sorted(2);
A_mat = [1/omega1, omega1; 1/omega2, omega2];
b_vec = [2*zeta1; 2*zeta2];
alpha_beta = A_mat \ b_vec;
alpha_R = alpha_beta(1); beta_R = alpha_beta(2);
C = alpha_R * M + beta_R * K;
Cred = C(freeDofs, freeDofs);

fprintf('\nRayleigh: alpha_R = %.6g, beta_R = %.6g\n', alpha_R, beta_R);

%% ---------------- SELECT TIME STEP h ----------------
mode_of_interest = min(mode_of_interest, numel(omega_sorted));
mode_of_interest = max(mode_of_interest, 1);
fi = omega_sorted(mode_of_interest) / (2*pi);  % Hz
Ti = 1/fi;
h = Ti / points_per_period;
if ~isfinite(h) || h <= 0
    error('Computed h invalid. Check modal data.');
end
fprintf('\nSelected h = %.6e s (based on mode %d, f=%.6f Hz)\n', h, mode_of_interest, fi);
t = 0:h:t_end;
nSteps = length(t);
fprintf('Time vector: 0:%g:%g (nSteps=%d)\n', h, t_end, nSteps);

%% --------------- BUILD TIME-VARYING NODAL FORCES (reduced DOFs) -------------
mid_node = ceil(nNode/2);
dof_mid_v = 2*(mid_node-1) + 1;
F_time = zeros(length(freeDofs), nSteps);
for k = 1:nSteps
    tk = t(k);
    if tk <= t_pulse
        Pdyn = P0 * (1 - tk / t_pulse);
    else
        Pdyn = 0;
    end
    Ptotal = P_static + Pdyn;
    Ffull = zeros(ndof,1); Ffull(dof_mid_v) = -Ptotal;
    F_time(:,k) = Ffull(freeDofs);
end

%% ---------------- INITIAL CONDITIONS ----------------
u = zeros(length(freeDofs),1);
v = zeros(length(freeDofs),1);
a = Mred \ (F_time(:,1) - Cred*v - Kred*u);

%% ---------------- NEWMARK PREP ----------------
beta = 1/4; gamma = 1/2;
a0 = 1/(beta*h^2); a1 = gamma/(beta*h);
Keff = Kred + a0*Mred + a1*Cred;
% Factorize Keff for faster solves (if fails, code falls back to backslash)
useLU = true;
try
    [Llu,Ulu,Plu] = lu(Keff);
catch
    useLU = false;
    warning('LU factorization failed; will use backslash for solves (slower).');
end

%% ---------------- TIME INTEGRATION ----------------
u_mid = zeros(1,nSteps);
theta_mid = zeros(1,nSteps);
idx_mid_reduced = find(freeDofs == dof_mid_v);
dof_mid_theta = dof_mid_v + 1;
idx_mid_theta_reduced = find(freeDofs == dof_mid_theta);

% store initial values
if ~isempty(idx_mid_reduced), u_mid(1) = u(idx_mid_reduced); end
if ~isempty(idx_mid_theta_reduced), theta_mid(1) = u(idx_mid_theta_reduced); end

fprintf('\nRunning Newmark integration (%d steps)...\n', nSteps);
tic;
for k = 1:nSteps-1
    u_hat = u + h*v + (h^2/2)*(1-2*beta)*a;
    v_hat = v + h*(1-gamma)*a;
    RHS = F_time(:,k+1) + Mred*(a0*u_hat) + Cred*(a1*u_hat);
    if useLU
        y = Plu * RHS;
        u_new = Ulu \ (Llu \ y);
    else
        u_new = Keff \ RHS;
    end
    a_new = a0*(u_new - u_hat);
    v_new = v_hat + h*gamma*a_new;
    if ~isempty(idx_mid_reduced), u_mid(k+1) = u_new(idx_mid_reduced); end
    if ~isempty(idx_mid_theta_reduced), theta_mid(k+1) = u_new(idx_mid_theta_reduced); end
    u = u_new; v = v_new; a = a_new;
end
elapsed = toc;
fprintf('Completed in %.2f s.\n', elapsed);

%% ---------------- SAVE TIME HISTORY CSV ----------------
Tcol = t(:);
Ucol = u_mid(:);
ThetaCol = theta_mid(:);
tbl = table(Tcol, Ucol, ThetaCol, 'VariableNames', {'time_s','u_mid_m','theta_mid_rad'});
writetable(tbl, csvFilename);
fprintf('Saved time-history CSV to: %s\n', fullfile(pwd, csvFilename));

%% ---------------- WRITE ANIMATION MP4 ----------------
if animateFlag
    fprintf('Writing animation to %s ...\n', videoFilename);
    % Determine sampling for frames to avoid too many frames
    nSave = max(1, round(nSteps / maxFramesDesired));
    % open video writer
    try
        vw = VideoWriter(videoFilename, 'MPEG-4');
        vw.FrameRate = videoFrameRate;
        open(vw);
        saveVideoOK = true;
    catch ME
        warning('VideoWriter error: %s\nWill skip video creation.', ME.message);
        saveVideoOK = false;
    end

    % Re-run integration and stream frames to video (do not store all frames in memory)
    u = zeros(length(freeDofs),1); v = zeros(length(freeDofs),1);
    a = Mred \ (F_time(:,1) - Cred*v - Kred*u);
    fig = figure('Name','Beam Motion Animation','Units','normalized','Position',[0.2 0.2 0.6 0.5]);
    ax = axes(fig);
    xnod = linspace(0, L, nNode);
    firstPlot = true;
    frameCount = 0;
    for k = 1:nSteps-1
        u_hat = u + h*v + (h^2/2)*(1-2*beta)*a;
        v_hat = v + h*(1-gamma)*a;
        RHS = F_time(:,k+1) + Mred*(a0*u_hat) + Cred*(a1*u_hat);
        if useLU
            y = Plu * RHS;
            u_new = Ulu \ (Llu \ y);
        else
            u_new = Keff \ RHS;
        end
        a_new = a0*(u_new - u_hat);
        v_new = v_hat + h*gamma*a_new;
        u = u_new; v = v_new; a = a_new;

        if mod(k, nSave) == 0
            fullDisp = zeros(ndof,1);
            fullDisp(freeDofs) = u;
            nodal_v = fullDisp(1:2:end);
            frameCount = frameCount + 1;
            % plot snapshot
            plot(ax, xnod/L, nodal_v, '-o', 'LineWidth', 1.5, 'MarkerSize', 4);
            if firstPlot
                firstPlot = false;
                % set y-limits based on first frame magnitude
                vmin = min(nodal_v); vmax = max(nodal_v);
                yrange = max(abs([vmin, vmax]));
                ylim(ax, [-1.2*yrange, 1.2*yrange]);
            end
            xlabel(ax, 'x / L'); ylabel(ax, 'vertical disp (m)');
            title(ax, sprintf('Beam motion (frame %d)', frameCount));
            grid(ax, 'on'); drawnow;
            if saveVideoOK
                frame = getframe(fig);
                writeVideo(vw, frame);
            else
                pause(0.02);
            end
        end
    end

    if saveVideoOK
        close(vw);
        fprintf('Saved MP4 to: %s\n', fullfile(pwd, videoFilename));
    else
        fprintf('Video not saved due to VideoWriter issue.\n');
    end
    close(fig);
end

fprintf('\nScript finished. CSV and (if created) MP4 are in: %s\n', pwd);
