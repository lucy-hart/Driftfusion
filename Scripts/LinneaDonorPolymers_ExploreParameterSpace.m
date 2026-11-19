n_values = 400;
params = zeros(n_values,4);

thickness = 55;
mu_n = 3;
Lex = 1;
ksep0 = 1;

rng(666,'twister');

params(:,1) = 20 + thickness.*rand(n_values,1);
params(:,2) = 10.^(-6 + mu_n.*rand(n_values,1));
params(:,3) = 10.^(-7 + Lex.*rand(n_values,1));
params(:,4) = 10.^(7 + ksep0.*rand(n_values,1));
writematrix(params,'params.csv')
n_points = 251;
scalar_results = zeros(n_values,3);
Jout = zeros(n_points, n_values);
error = zeros(n_points,1);
%%
par = pc('Input_files/LinneaDonorPolymers.csv');
par.vsr_check = 0;
par.light_source1 = 'laser';
par.laser_lambda1 = 550;
par.pulsepow = 95;
par = refresh_device(par);

active = par.active_layer;

for i = 1:n_values
    par.d(active) = params(i,1)*1e-7;
    par.mu_n(active) = params(i,2);
    par.L_ex(active) = params(i,3);
    par.ksep0(active) = params(i,4);
    par = refresh_device(par);
    eqm = equilibrate(par);
    try
        solJV = doCV(eqm.el, 1, 0.99, 1.00, -15, 1e-1, 0.5, n_points);
        x = solJV.par.x_sub;
        gxt = dfana.calcg(solJV);
        Jgen = par.e*trapz(x, gxt(1,:))';
        scalar_results(i,1) = Jgen(1);
        Jout(:,i) = dfana.calcJ(solJV).tot(:,1);
        stats = CVstats(solJV);
        scalar_results(i,2) = stats.Jsc_r;
        scalar_results(i,3) = stats.Voc_r;
    catch
        warning("JV solution failed.")
        error(i) = 1;
    end
end

Vapp = dfana.calcVapp(solJV);
writematrix(error, 'error.csv')
writematrix(scalar_results, 'scalar_results.csv')
writematrix(Jout, 'Jout.csv')
writematrix(Vapp, 'Vapp.csv')

%%
figure('Name', 'EQE_V')
hold on
for i = 1:n_values
    plot(-Vapp, -100*Jout(:,i)./scalar_results(i,1))
end
hold off

xlabel('Voltage (V)')
xlim([0, 15])
ylabel('EQE (%)')