symm=readmatrix("a4_symm.dat");
t1=symm(:,1);p1=symm(:,2);a41=symm(:,4);
asymm=readmatrix("a4_asymm.dat");
t2=asymm(:,1);p2=asymm(:,2);a42=asymm(:,4);

figure(1)
plot(t1/(0.19*24*30), p1, "k", "LineWidth", 2)
xlabel("time (months)")
ylabel("$p$", "Interpreter", "latex")
set(gca, "FontSize", 20)

figure(2)
plot(t1/(0.19*24*30), a41, "k", "LineWidth", 2)
xlabel("time (months)")
ylabel("$\alpha_4$", "Interpreter", "latex")
set(gca, "FontSize", 20)


figure(3)
plot(t2/(0.19*24*30), p2, "k", "LineWidth", 2)
xlabel("time (months)")
ylabel("$p$", "Interpreter", "latex")
set(gca, "FontSize", 20)


figure(4)
plot(t2/(0.19*24*30), a42, "k", "LineWidth", 2)
xlabel("time (months)")
ylabel("$\alpha_4$", "Interpreter", "latex")
set(gca, "FontSize", 20)