par = pc('Input_files/LinneaY6CuSCN.csv');
%par.vsr_mode = 0;
par.vsr_check = 0;
get_dark = 0;
% par.AbsTol = 1e-8;
% par.RelTol = 1e-5;
par.light_source1 = 'laser';
par.laser_lambda1 = 550;
par.pulsepow = 95;
par = refresh_device(par);

if get_dark == 1
    % par.AbsTol = 1e-8;
    % par.RelTol = 1e-8;
    eqm = equilibrate(par);
    JVsol_dark = doCV(eqm.el, 0, 0.99, 1, -15, 1e-4, 0.5, 351);
    Jdark = dfana.calcJ(JVsol_dark);
    Vapp = dfana.calcVapp(JVsol_dark);
    figure('Name', 'Dark_JV')
    plot(Vapp, 1e3*Jdark.tot(:,1))
    ylim([-10,10])
end
%%
tpoints = 351;
thicknesses = [-5.1 -5.05 -5.0];%[20 40 60];
num_samples = length(thicknesses);

JVsols = cell(1,num_samples);
Jgen = zeros(tpoints,num_samples);
Jsep = zeros(tpoints,num_samples);
Jout = zeros(tpoints,num_samples);

for i = 1:num_samples
    par.EF0(1) = thicknesses(i);%*1e-7;
    %par.Phi_left = thicknesses(i);
    par = refresh_device(par);
    eqm = equilibrate(par);
    JVsols{i} = doCV(eqm.el, 0, 0.99, 1.00, -2, 1e-1, 0.5, tpoints);
    Plot_Current_Contributions(JVsols{i})
    x = JVsols{i}.par.x_sub;
    gxt = dfana.calcg(JVsols{i});
    Gex = dfana.calcGex(JVsols{i},"sub");
    Jgen(:,i) = par.e*trapz(x, gxt(1,:))';
    Jsep(:,i) = par.e*trapz(x, Gex(:,:), 2)';
    Jout(:,i) = dfana.calcJ(JVsols{i}).tot(:,1);
end

Vapp = dfana.calcVapp(JVsols{1});

%%
line_colour = {[0.8500 0.3250 0.0980], ... 
                [0 0.4470 0.7410],...
                [0.4660 0.6740 0.1880]};
figure('Name', 'EQE_V')
hold on
for i = 1:num_samples
    plot(-Vapp, -100*Jout(:,i)./Jgen(:,i), 'color', line_colour{i})
    % plot(-Vapp, 100*Jsep(:,i)./Jgen(:,i), 'color', 'black', ...
    %     'LineStyle', '--')
end
hold off

xlabel('Voltage (V)')
xlim([0, 15])
ylabel('EQE (%)')
%legend({'20 nm','40 nm', '60 nm'}, 'Location', 'bestoutside')

%%
line_colour = {[0.8500 0.3250 0.0980], ... 
                [0 0.4470 0.7410],...
                [0.4660 0.6740 0.1880]};
figure('Name', 'JV')
hold on
for i = 1:num_samples
    plot(Vapp, 1e3*Jout(:,i), 'color', line_colour{i})
    % plot(-Vapp, 100*Jsep(:,i)./Jgen(:,i), 'color', 'black', ...
    %     'LineStyle', '--')
end
hold off

xlabel('Voltage (V)')
xlim([-1, 1])
ylabel('Current Density (mA cm^{-2})')
ylim([-1, 25])
legend({'-5.25 eV','-5.15 eV', '-5.05 eV'})

%%
line_colour = {[0.8500 0.3250 0.0980], ... 
                [0 0.4470 0.7410],...
                [0.4660 0.6740 0.1880]};
figure('Name', 'EQE_F')
hold on
for i = 1:num_samples
    plot(-Vapp/(1e7*JVsols{i}.par.d(par.active_layer)), ...
        -100*Jout(:,i)./Jgen(:,i), 'color', line_colour{i})
end
hold off

xlabel('Field (V/nm)')
xlim([0, 1])
ylabel('EQE (%)')
%legend({'20 nm','40 nm','60 nm'}, 'Location', 'bestoutside')

%%
line_colour = {[0.8500 0.3250 0.0980], ... 
                [0 0.4470 0.7410],...
                [0.4660 0.6740 0.1880]};
figure('Name', 'EQE_V_NormToLaserPower')
hold on
for i = 1:num_samples
    plot(-Vapp, -100*Jout(:,i)/par.pulsepow, 'color', line_colour{i})
    % plot(-Vapp, 100*Jsep(:,i)./Jgen(:,i), 'color', 'black', ...
    %     'LineStyle', '--')
end
hold off

xlabel('Voltage (V)')
xlim([0, 15])
ylabel('EQE (%)')
%legend({'20 nm','40 nm', '60 nm'}, 'Location', 'bestoutside')