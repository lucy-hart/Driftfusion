par = pc("Input_files/pn_heterojunction.csv");
par.vsr_mode = 0;
eqm = equilibrate(par);
JV_sol_el = doCV(eqm.el, 1, -0.3, 1.0, -0.3, 1e-2, 1, 261);

Plot_Current_Contributions(JV_sol_el)

%%
par = pc("Input_files/pn_heterojunction.csv");
par.vsr_mode = 0;
Vstart = -0.3;
Vend = 1.0;
suns = 1;
npoints = 100*(Vend-Vstart) + 1;
thicknesses = [20 30 40];
Nvars = length(thicknesses);

current = zeros(npoints, Nvars);
current_dark = zeros(npoints, Nvars);
solutions = cell(1,Nvars);
solutions_dark = cell(1,Nvars);
for i = 1:Nvars
    par.d(1) = thicknesses(i)*1e-7; %distances are in cm
    par = refresh_device(par);
    eqm = equilibrate(par);
    solutions{i} = doCV(eqm.el, suns, Vstart, Vend, Vstart, ...
        1e-2, 0.5, npoints);
    solutions_dark{i} = doCV(eqm.el, 0, Vstart, Vend, Vstart, ...
        1e-2, 0.5, npoints);    
    current(:,i) = dfana.calcJ(solutions{i}).tot(:,1);
    current_dark(:,i) = dfana.calcJ(solutions_dark{i}).tot(:,1);
end
Vapp = dfana.calcVapp(solutions{1});

%%
figure('Name', 'Effect of Donor Thickness')
labels = {'', '20 nm', '30 nm', '40 nm'};

hold on
plot(Vapp, zeros(1,length(Vapp)), 'black', 'LineWidth', 1)
for i = 1:Nvars
    plot(Vapp, 1e3*current(:,i));
end
hold off

xlabel('Voltage (V)')
ylabel('Current Density (mA cm^{-2})')
xlim([min(Vapp), max(Vapp)])
ylim([-10,10])
legend(labels)

%%
par = pc("Input_files/pn_heterojunction.csv");
par.vsr_mode = 0;
FermiLevels = [-4.15 -5.1];
Nvars = length(FermiLevels);

current = zeros(npoints, Nvars);
solutions = cell(1,Nvars);
for i = 1:Nvars
    par.EF0(1) = FermiLevels(i);
    par = refresh_device(par);
    eqm = equilibrate(par);
    solutions{i} = doCV(eqm.el, 1, Vstart, Vend, Vstart, ...
        1e-2, 0.5, npoints);
    current(:,i) = dfana.calcJ(solutions{i}).tot(:,1);
end

%%
figure('Name', 'Effect of Donor Doping')
labels = {'', 'Intrinsic', 'Highly Doped'};

hold on
plot(Vapp, zeros(1,length(Vapp)), 'black', 'LineWidth', 1)
for i = 1:Nvars
    plot(Vapp, 1e3*current(:,i));
end
hold off

xlabel('Voltage (V)')
ylabel('Current Density (mA cm^{-2})')
xlim([min(Vapp), max(Vapp)])
ylim([-10,10])
legend(labels)