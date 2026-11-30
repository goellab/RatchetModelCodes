%%% Plots the trajectories as well as the bifurcation diagrams of alpha1
beep off;

%%%% Bistable a1
figure;
data =readmatrix("a1rise.dat");
t=data(:,1);
p=data(:,2);
t=t/(0.19*24*30*12);
plot(t, p, "k","LineWidth", 2)
xlabel("time (years)")
ylabel("$p$", "Interpreter","latex")
set(gca, "FontSize", 20)


%%%% Monostable a1
figure;
data = readmatrix("a1rise2.dat");
t=data(:,1);
p=data(:,2);
t=t/(0.19*24*30*12);
plot(t, p, "k","LineWidth", 2)
xlabel("time (years)")
ylabel("$p$", "Interpreter","latex")
set(gca, "FontSize", 20)



%% Plot a1: monostable bif
figure;
ffile=readmatrix("a1high_bif.dat");
a1=ffile(:,1);p=ffile(:,2);
plot(a1, p,"k","LineWidth", 2)
xlabel("$\alpha_1$", "Interpreter", "latex")
ylabel("$p$", "Interpreter", "latex")
set(gca, "FontSize", 20)


%% Plot the bistable a1
ffile1=readmatrix("a1lowbif.dat");
a1=ffile1(:,1);p=ffile1(:,2);
ffile2=readmatrix("a1highbif2.dat");
ffile2 = ffile2(2:end,:); a12=ffile2(:,1);p12=ffile2(:,2);
ffile3 = readmatrix("a1high_2bif.dat");
a31=ffile3(:,1); p31=ffile3(:,2);
figure;
plot(a1(1:12), p(1:12),"k","LineWidth", 2)
hold on
plot(a1(13:17), p(13:17),"k--","LineWidth", 0.5)
plot(a12, p12, "k", 'LineWidth',2)
plot(a31(11:end), p31(11:end) ,"k--", "LineWidth", 0.5)
xlabel("$\alpha_1$", "Interpreter", "latex")
ylabel("$p$", "Interpreter", "latex")
set(gca, "FontSize", 20)
xlim([0 0.1])

