beep off;

%% Symmetric alpha4 adaptation plot
figure;
[t, y] = newBkr_a4symm();
p = y(:,1);
plot(t/(0.19*24*30), p , "k", "LineWidth",2)
ylabel("$p$", "Interpreter","latex")
xlabel("time (months)")
set(gca,"FontSize", 20) 
figure;
plot(t/(0.19*24*30), y(:,3), "k", "LineWidth",2)
ylabel("$\alpha_4$", "Interpreter","latex")
xlabel("time (months)")   
set(gca,"FontSize", 20)

%% ASymmetric alpha4 adaptation plot
figure;
[t, y] = newBkr_a4asymm();
p = y(:,1);
plot(t/(0.19*24*30), p , "k", "LineWidth",2)
text(3.65,0.8,'I', "Interpreter", "latex",'FontSize',20)
text(9.55,0.25,'II', "Interpreter", "latex",'FontSize',20)
text(16.55,0.25,'III', "Interpreter", "latex",'FontSize',20)
text(19.15,0.8,'IV', "Interpreter", "latex",'FontSize',20)
text(21.25,0.25,'V', "Interpreter", "latex",'FontSize',20)
ylabel("$p$", "Interpreter","latex")
xlabel("time (months)")
set(gca,"FontSize", 20) 
figure;
plot(t/(0.19*24*30), y(:,3), "k", "LineWidth",2)
xline(3.451, 'k--')
xline(18.9896, 'k--')
ylabel("$\alpha_4$", "Interpreter","latex")
xlabel("time (months)")   
set(gca,"FontSize", 20)


function [tspan, y] = newBkr_a4asymm()
    alp2 = 8; alp1 = 0.05; gam = 1.25; alp3 = 0.5;
    % alp4_max = 4.5;
    alp4_max = 5; 
    f = 5; tau_up = 1; tau_down = 8; totT = 3200;
    tspan = linspace(0, totT, totT * 10);

    p_init = 0.02; a_init = 0.03; alpha4_init = 3.5; 

    pt1 = 479.0;
    pt2 = 1277.0;    
    pt3 = 2239.0;
    pt4 = 2590.0;
    pt5 = 2879.0;
    pt6 = totT;

    pv1=0.08; pv2 = 0.3;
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
                if alpha4 >= alp4_max - 0.001
                    going_up = false;
                end
            else
                dalpdt = (alpha4_init - alpha4) / tau_down;
                if alpha4 <= alpha4_init + 0.001
                    triggered = false;
                end
            end
        else
            dalpdt = (alpha4_init - alpha4) / tau_down;
        end

        dydt = [dpdt; dadt; dalpdt];
    end

    [ts, ys] = ode45(@Bode, tspan(tspan<pt1), [p_init; a_init; alpha4_init], options);
    ys_i = ys(end,1) + pv2;
    [tb, yb] = ode45(@Bode, tspan(tspan>=pt1 & tspan<pt2), [ys_i, ys(end, 2), ys(end, 3)], options);
    yb_i = yb(end,1) + pv1;
    [ta, ya] = ode45(@Bode, tspan(tspan>=pt2 & tspan<pt3), [yb_i, yb(end, 2), yb(end, 3)], options);
    ya_i = ya(end,1) + pv1;
    [tc, yc] = ode45(@Bode, tspan(tspan>=pt3 & tspan<pt4), [ya_i, ya(end, 2), ya(end, 3)], options);
    yc_i = yc(end,1) + pv2;
    [td, yd] = ode45(@Bode, tspan(tspan>=pt4 & tspan<pt5), [yc_i, yc(end, 2), yc(end, 3)], options);
    yd_i = yd(end,1) + pv1;
    [te, ye] = ode45(@Bode, tspan(tspan>=pt5 & tspan<pt6), [yd_i, yd(end, 2), yd(end, 3)], options);

    tspan = [ts; tb ; ta; tc; td; te];
    y = [ys; yb; ya; yc; yd; ye];

end



function [tspan, y] = newBkr_a4symm()
    alp2 = 8; alp1 = 0.05; gam = 1.25; alp3 = 0.5;
    % alp4_max = 4.5;
    alp4_max = 5; 
    f = 5; tau_up = 1; tau_down = 8; totT = 3200;
    tspan = linspace(0, totT, totT * 10);

    p_init = 0.02; a_init = 0.03; alpha4_init = 3.5; 

    pt1 = 472.0;
    pt2 = 1277.0;    
    pt3 = 2239.0;
    pt4 = 2590.0;
    pt5 = 2879.0;
    pt6 = totT;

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
    yb_i = yb(end,1) + pv;
    [ta, ya] = ode45(@Bode, tspan(tspan>=pt2 & tspan<pt3), [yb_i, yb(end, 2), yb(end, 3)], options);
    ya_i = ya(end,1) + pv;
    [tc, yc] = ode45(@Bode, tspan(tspan>=pt3 & tspan<pt4), [ya_i, ya(end, 2), ya(end, 3)], options);
    yc_i = yc(end,1) + pv;
    [td, yd] = ode45(@Bode, tspan(tspan>=pt4 & tspan<pt5), [yc_i, yc(end, 2), yc(end, 3)], options);
    yd_i = yd(end,1) + pv;
    [te, ye] = ode45(@Bode, tspan(tspan>=pt5 & tspan<pt6), [yd_i, yd(end, 2), yd(end, 3)], options);

    tspan = [ts; tb ; ta; tc; td; te];
    y = [ys; yb; ya; yc; yd; ye];

end



