%% Plots the metastable delocking figures, and the corresponding alpha4

beep off;
figure;
[t, y] = newBkr_a4();
[t2, y2, dpdt] = newBkr_os();
p = y(:,1); p2 = y2(:,1);
plot(t2/(0.19*24), p2 , "k--", "LineWidth",2)
hold on
plot(t2/(0.19*24), dpdt, "k:", "LineWidth",2)
plot(t/(0.19*24), p , "k", "LineWidth",2)
ylabel('$\mathrm{Information\ in\ } p$', 'Interpreter','latex')
xlabel("time (days)")   
xline(8.69, 'k-.')
ylim([-0.45 0.55])
xlim([6 15])
set(gca,"FontSize", 20)
lg=legend("$p(t)$", "$\dot p$", "$\alpha_4 \rightarrow p(t)$", "Interpreter", "latex");
lg.Location="southwest";
lg.FontSize=15;

figure;
plot(t/(0.19*24), y(:,3), "k", "LineWidth",2)
ylabel("$\alpha_4$", "Interpreter","latex")
xlabel("time (days)")   
set(gca,"FontSize", 20)
xlim([6 15])


function [tspan, y, dpdt] = newBkr_os()
    alp2 = 8; alp1 = 0.05; gam = 1.25; alp3 = 0.5; alpha4=3.5; 
    f = 5; totT = 100;
    tspan = linspace(0, totT, totT * 10);

    p_init = 0.07; a_init = 0.07; 

    pt1 = 30.0; pt2 = totT;
    pv = 0.08;
    options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

    function dydt = Bode(t, y)
        p = y(1);
        a = y(2);

        dpdt = -gam * p + alp1/(1 + f*a.^2) + (alp2*p.^2/(1 + p.^2))/(1 + a.^2);
        dadt = -a + alpha4 * p.^2 / (alp3^2 + p.^2);
        dydt = [dpdt; dadt];
    end
    [ts, ys] = ode45(@Bode, tspan(tspan < pt1), [p_init; a_init], options);
    ys_i = ys(end,1) + pv;
    [tb, yb] = ode45(@Bode, ...
        tspan(tspan >= pt1 & tspan < pt2), ...
        [ys_i, ys(end, 2)], options);
    tspan = [ts; tb];
    y = [ys; yb];
    p = y(:,1);
    a = y(:,2);

    dpdt = -gam * p + alp1 ./ (1 + f * a.^2) + (alp2 * p.^2 ./ (1 + p.^2)) ./ (1 + a.^2);
end




function [tspan, y] = newBkr_a4()
    alp2 = 8; alp1 = 0.05; gam = 1.25; alp3 = 0.5;
    alp4_max = 5; 
    f = 5; tau_up = 1; tau_down = 8; totT = 100;
    tspan = linspace(0, totT, totT * 10);

    p_init = 0.07; a_init = 0.07; alpha4_init = 3.5; 

    pt1 = 30.0; pt2 = totT;
    pv=0.08;
    options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

    persistent triggered going_up
    triggered = false;
    going_up = true;

    dpdt_threshold = 1e-4;  

    function dydt = Bode(t, y)
        persistent dpdt_prev
        if isempty(dpdt_prev)
            dpdt_prev = 0;
        end

        p = y(1);
        a = y(2);
        alpha4 = y(3);

        dpdt = -gam * p + alp1 / (1 + f * a.^2) + (alp2 * p.^2 / (1 + p.^2)) / (1 + a.^2);
        dadt = -a + alpha4 * p.^2 / (alp3^2 + p.^2);

        if ~triggered && (dpdt_prev < -dpdt_threshold) && (dpdt > dpdt_threshold)
            triggered = true;
            going_up = true;
        end

        dpdt_prev = dpdt;

        if triggered
            if going_up
                dalpdt = (alp4_max - alpha4) / tau_up;
                if alpha4 >= alp4_max - 0.01
                    going_up = false;
                end
            else
                dalpdt = (alpha4_init - alpha4) / tau_down;
                if alpha4 <= alpha4_init + 0.01
                    triggered = false;
                end
            end
        else
            dalpdt = (alpha4_init - alpha4) / tau_down;
        end

        dydt = [dpdt; dadt; dalpdt];
    end

    [ts, ys] = ode45(@Bode, tspan(tspan<pt1), [p_init; a_init; alpha4_init], options);
    ys_i = ys(end,1) + pv;
    [tb, yb] = ode45(@Bode, tspan(tspan>=pt1 & tspan<pt2), [ys_i, ys(end, 2), ys(end, 3)], options);
    tspan = [ts; tb];
    y = [ys; yb];

end



