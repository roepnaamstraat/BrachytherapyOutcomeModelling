%% Code to do equivalence relations
clc
clear all
close all

%% Loading data
% Initialise paths
addpath('Data');
addpath('Figures');
addpath('Temp');
addpath('Utilities');

ColVec  = brewermap(7,'RdYlBu');
ColVec(3,:) = [0.4 0.4 0.4];
indC    = [1,3,7];

% Parameter initialisation
am      = 0.3;      % [Gy-1]: mean value of alpha
abT     = 10;       % [Gy]: alpha/beta ratio target
abNT    = 3;        % [Gy]: alpha/beta ratio normal tissue
T_dT    = 4.5;      % [days]: doubling time, taken from Huang et al. (2012)
T_kT    = 19;       % [days]: kick-off time, taken from Huang et al. (2012)
lamT    = log(2)/T_dT;   % [days^-1]: repopulation constant
lamNT   = 0;
T_b     = 38;       % [days]: time of 1st BT fraction after start of EBRT
delta   = 3.5;      % [days]: take 2 fractions per week
n_b0    = 3;        % default fractionation
n_values_fw = n_b0:.01:8; % range of fractions 
n_values_bw = n_b0:-.01:1; % range of fractions 
n_values = [flip(n_values_bw(2:end)),n_values_fw]; 
D_aimT  = 90;       % [EQD2]: total CTVHR D90 EQD2
D_aimNT = 80;       % [EQD2]: total D2cm3 EQD2, e.g., bladder
n_e     = 25;       % []: number of EBRT fractions
d_e     = 1.8;      % [Gy]: Gy per EBRT fraction
aval    = -15;      % []: shape parameter of gEUBED

load("Data\m20250929_RS_WP0_MAT_PatientDataDifferentialDVH_V4.mat");
N    = 5000;       % number of voxels

%% Perform equivalence analysis
% Convert differential DVH to one with voxels (makes more sense for our calculations)
dVoxels = zeros(size(vClin,1),N);
vVoxels = zeros(size(vClin,1),N);
for j = 1:size(vClin,1)
    v    = vClin(j,:)*VPat(j,:); % absolute volume per bin
    d    = DClin(j,:);           % dose of the bin
    Vcum = cumsum(flipud(v));
    [Vcum,in] = unique(Vcum);
    d    = d(1,in);

    Vcumvoxels = ((1:N)') * VPat(j,:)/N; % equally spaced cumulative volume vector
    dVoxels(j,:) = interp1(Vcum, d, Vcumvoxels, 'linear', 'extrap'); % resampled dose per voxel
    vVoxels(j,:) = ones(N,1)*VPat(j,:)/N; % equally spaced volume vector
end

% Formulas for BED / gEUBED
BED_NT     = @(d,n) n.*d.*(1+d./abNT);
cBEDNT     = (D_aimNT-n_e*d_e*(1+d_e/(abNT))/(1+2/(abNT)))*(1+2/(abNT)); % constant BT BED for normal tissue
dpresNT    = @(n) (-n+sqrt(n.^2+4*cBEDNT*n./(abNT)))./(2*n./(abNT));     % prescribed BT normal tissue dose for a certain number of fractions
cBEDT      = (D_aimT-n_e*d_e*(1+d_e/(abT))/(1+2/(abT)))*(1+2/(abT));     % constant BT BED for target (CTVHR)
dpresT     = @(n) (-n+sqrt(n.^2+4*cBEDT*n./(abT)))./(2*n./(abT));        % prescribed BT target dose for a certain number of fractions

E_EBRT     = n_e*d_e*(1+d_e/abT);                                        % [Gy]: constant EBRT BED in target
E_set      = [0, E_EBRT];                                                % model 1: BT only, model 2: EBRT + BT
lam_set    = [0, lamT];                                                  % repopulation 1: none, repopulation 2: with

dT         = @(n) max(0,(n-1).*delta + T_b - T_kT);                      %  = @(n) T_b - T_kT + 7*floor((n-1)/2) + max(0,floor((n-2)/4)) + mod(n-1,2);
BED_T      = @(d,n,lambda,E) E + n.*d.*(1+d./(abT))-(lambda./am).*dT(n); % target BED, E = constant EBRT contribution (0 for BT only)
gEUBEDT    = @(vi,di,n,lambda,E,a) (sum(vi.*BED_T(di,n,lambda,E).^(a))).^(1/a); % gEUBED for target

s0   = dpresT(3)./dpresNT(3);                                            % s at default fractionation
nk0  = find(n_values==n_b0);
kEnd = [length(n_values),1];                                             % end index for forward / backward integration
nP   = size(vClin,1);

s_nu   = zeros(nP,length(n_values),2,2);                                 % dimensions: patient, n, model, repopulation
Dtot   = zeros(nP,length(n_values),2,2);
gEUBEDTvalues = zeros(nP,length(n_values),2,2);                          % must remain constant in n

% Loop over patients
for j = 1:nP
    ti    = dVoxels(j,:)./(dpresNT(n_b0)*s0);
    vi    = vVoxels(j,:);

    for m = 1:2
        for r = 1:2
            % Initialize
            E      = E_set(m);
            lambda = lam_set(r);
            s      = zeros(size(n_values));
            s(nk0) = s0;

            % Do forward (dir = 1) and backward (dir = -1) Euler integration of ds/dn to obtain s
            for idir = 1:2
                dir = [1,-1];
                dir = dir(idir);
                for k = nk0:dir:kEnd(idir)
                    n = n_values(k);

                    % Change voxel dose
                    d  = dpresNT(n);
                    di = ti*d*s(k);

                    % Determine part independent of ds/dn
                    cPart = vi.*BED_T(di,n,lambda,E).^(aval-1);
                    A_i   = di.*(1+di/abT) - lambda/am*delta + s(k)*ti.*(-d.*(1+d./abNT)).*(1+2*di./abT)./(1+2*d/abNT);
                    B_i   = n.*ti.*d.*(1+2.*di/abT);

                    numerator   = sum(cPart.*A_i);
                    denominator = sum(cPart.*B_i);
                    s_dot       = -numerator / denominator;

                    % Integrate in N (Euler step)
                    if k ~= kEnd(idir)
                        s(k+dir) = s(k) + s_dot*(n_values(k+dir) - n_values(k));
                    end

                    gEUBEDTvalues(j,k,m,r) = gEUBEDT(vi,di,n,lambda,E,aval); % must remain constant
                end
            end

            % Compute outcomes
            s_nu(j,:,m,r) = s;
            Dtot(j,:,m,r) = s.*n_values.*dpresNT(n_values);
        end
    end

    % BED iso-effect
    s_uni(j,:) = dpresT(n_values)./dpresNT(n_values);
    Dtotbed(j,:) = n_values.*dpresT(n_values);
end

%% Plots
% Figure 1: original (BT only), Figure 2: total (EBRT + BT)
plot_model(n_values,n_b0,s_nu(:,:,1,2),s_nu(:,:,1,1),s_uni,Dtot(:,:,1,2),Dtot(:,:,1,1),Dtotbed,ColVec,'BT-only gEUBED');
plot_model(n_values,n_b0,s_nu(:,:,2,2),s_nu(:,:,2,1),s_uni,Dtot(:,:,2,2),Dtot(:,:,2,1),Dtotbed,ColVec,'Total (EBRT+BT) gEUBED');

% Figure 3: comparison of the mean curves
figure;
set(gcf,'Visible','on', 'Position', get(0, 'Screensize'))
subplot(1,2,1);
p1 = plot(n_values, s_uni(1,:),'-', 'LineWidth',2,'Color',ColVec(1,:));
hold on
p2 = plot(n_values, mean(s_nu(:,:,1,2),1),'--','LineWidth',2,'Color',ColVec(3,:));
p3 = plot(n_values, mean(s_nu(:,:,1,1),1),'-.','LineWidth',2,'Color',ColVec(7,:));
p4 = plot(n_values, mean(s_nu(:,:,2,2),1),':','LineWidth',3,'Color',ColVec(3,:));
p5 = plot(n_values, mean(s_nu(:,:,2,1),1),':','LineWidth',3,'Color',ColVec(7,:));
xlabel('Number of fractions n'); ylabel('Scaling factors');
ylim([1 2])
xlim([1 8])
xticks(1:1:8)
set(gca,'FontName','Bahnschrift Light','FontSize',18,'LineWidth',1.5);

subplot(1,2,2);
plot(n_values, Dtotbed(1,:),'-', 'LineWidth',2,'Color',ColVec(1,:));
hold on
plot(n_values, mean(Dtot(:,:,1,2),1),'--','LineWidth',2,'Color',ColVec(3,:));
plot(n_values, mean(Dtot(:,:,1,1),1),'-.','LineWidth',2,'Color',ColVec(7,:));
plot(n_values, mean(Dtot(:,:,2,2),1),':','LineWidth',3,'Color',ColVec(3,:));
plot(n_values, mean(Dtot(:,:,2,1),1),':','LineWidth',3,'Color',ColVec(7,:));
xlabel('Number of fractions n'); ylabel('Total physical dose (Gy)');
xticks(1:1:8)
ylim([0 50])
xlim([1 8])
legend([p1,p2,p3,p4,p5],{'s_{uni}','BT-only repopulation','BT-only no repopulation','Total repopulation','Total no repopulation'},'Location','southeast')
set(gca,'FontName','Bahnschrift Light','FontSize',18,'LineWidth',1.5);
sgtitle('Comparison BT-only vs total gEUBED','FontName','Bahnschrift Light','FontSize',20);

%% Functions
function [lo,hi] = bands(x,i0)
    % 5th/95th percentile band, reversed beyond the default fractionation
    lo = [prctile(x(:,1:i0),5,1),prctile(x(:,i0+1:end),95,1)];
    hi = [prctile(x(:,1:i0),95,1),prctile(x(:,i0+1:end),5,1)];
end

function plot_model(n_values,n_b0,s_nu_repop,s_nu_norepop,s_uni,Dtot_repop,Dtot_norepop,Dtotbed,ColVec,ttl)
    i0    = find(n_values==n_b0);
    xval  = [n_values,flip(n_values),n_values(1)];

    figure;
    set(gcf,'Visible','on', 'Position', get(0, 'Screensize'))
    subplot(1,2,1);
    [lo,hi] = bands(s_nu_repop,i0);
    plot(polyshape(xval,[lo(1,:),flip(hi(1,:)),lo(1,1)]),'FaceColor',ColVec(3,:),'FaceAlpha',0.3,'EdgeColor','none')
    hold on
    [lo,hi] = bands(s_nu_norepop,i0);
    plot(polyshape(xval,[lo(1,:),flip(hi(1,:)),lo(1,1)]),'FaceColor',ColVec(7,:),'FaceAlpha',0.3,'EdgeColor','none')

    plot(n_values, s_uni(1,:),'-', 'LineWidth',2,'Color',ColVec(1,:));
    plot(n_values, mean(s_nu_repop,1),'--','LineWidth',2,'Color',ColVec(3,:));
    plot(n_values, mean(s_nu_norepop,1),'-.','LineWidth',2,'Color',ColVec(7,:));
    xlabel('Number of fractions n'); ylabel('Scaling factors');
    ylim([1 2])
    xlim([1 8])
    xticks(1:1:8)
    set(gca,'FontName','Bahnschrift Light','FontSize',18,'LineWidth',1.5);

    subplot(1,2,2);
    [lo,hi] = bands(Dtot_repop,i0);
    plot(polyshape(xval,[lo(1,:),flip(hi(1,:)),lo(1,1)]),'FaceColor',ColVec(3,:),'FaceAlpha',0.3,'EdgeColor','none')
    hold on
    [lo,hi] = bands(Dtot_norepop,i0);
    plot(polyshape(xval,[lo(1,:),flip(hi(1,:)),lo(1,1)]),'FaceColor',ColVec(7,:),'FaceAlpha',0.3,'EdgeColor','none')

    p4 = plot(n_values, Dtotbed(1,:),'-', 'LineWidth',2,'Color',ColVec(1,:));
    p5 = plot(n_values, mean(Dtot_repop,1),'--', 'LineWidth',2,'Color',ColVec(3,:));
    p6 = plot(n_values, mean(Dtot_norepop,1),'-.', 'LineWidth',2,'Color',ColVec(7,:));
    xlabel('Number of fractions n'); ylabel('Total physical dose (Gy)');
    xticks(1:1:8)
    ylim([0 50])
    xlim([1 8])
    legend([p4,p5,p6],{'s_{uni}','s_{nf} repopulation','s_{nf} no repopulation'},'Location','southeast')
    set(gca,'FontName','Bahnschrift Light','FontSize',18,'LineWidth',1.5);
    sgtitle(ttl,'FontName','Bahnschrift Light','FontSize',20);
end
