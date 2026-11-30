beep off;

%% alpha4 adaptation with slow f dynamics: one flare every 3 months
% a4rule = "ode": alpha4 rises while dp/dt > 1e-2, as in f3months.ode
% a4rule = "m"  : alpha4 rule of adaptation_symmAsymmPlots.m (fires when p turns back up)
a4rule = "ode";

[t, y] = newBkr_f3months(a4rule);
% save('f3months.mat','t','y');
month = 0.19*24*30;
global fmin;
fmin=0.1;
figure;
plot(t/month, y(:,1), "k", "LineWidth",2)
ylabel("$p$", "Interpreter","latex")
xlabel("time (months)")
set(gca,"FontSize", 20)

figure;
plot(t/month, y(:,3), "k", "LineWidth",2)
yline(4, 'k--')                       % a4pth: f falls while alpha4 is above this
ylabel("$\alpha_4$", "Interpreter","latex")
xlabel("time (months)")
set(gca,"FontSize", 20)

figure;
plot(t/month, y(:,4), "k", "LineWidth",2)
yline(fmin, 'k--')                   
ylabel("$f$", "Interpreter","latex")
xlabel("time (months)")
ylim([0 5.5])
set(gca,"FontSize", 20)


function [tspan, y] = newBkr_f3months(a4rule)
    global fmin;
    alp2 = 8; alp1 = 0.05; gam = 1.25; alp3 = 0.5;
    alp4_max = 5; alp4_pth = 4;
    tau_up = 1; tau_down = 8; 
    eps1 = 7.5e-2; eps2 = 3e-3;  
    fstd = 5;      
    totT = 4200;
    tspan = linspace(0, totT, totT * 10);

    p_init = 0.02; a_init = 0.03; alpha4_init = 3.5; f_init = 5;
    % one flare every 3 months (410.4 = 0.19*24*90), ten flares
    
    pts = 410.4 * (1:10);
    pv  = 0.08;
    options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

    persistent triggered going_up
    triggered = false;
    going_up = true;

    dpdt_threshold = 1e-4;
    gate = 0;                 % as in the .ode: alpha4 cannot respond before the first flare
    z_on = 1e-2;              % "ode" rule: alpha4 rises while gate*dpdt > z_on

    function dydt = Bode(t, y)
        persistent dpdt_prev
        if isempty(dpdt_prev)
            dpdt_prev = 0;
        end

        p = y(1);
        a = y(2);
        alpha4 = y(3);
        f = y(4);

        dpdt = -gam * p + alp1 / (1 + f * a.^2) + (alp2 * p.^2 / (1 + p.^2)) / (1 + a.^2);
        dadt = -a + alpha4 * p.^2 / (alp3^2 + p.^2);

        if strcmp(a4rule, "ode")
            if gate * dpdt > z_on
                dalpdt = (alp4_max - alpha4) / tau_up;
            else
                dalpdt = (alpha4_init - alpha4) / tau_down;
            end
        else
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
        end

        % f: frozen at the trip-wire, falls while alpha4 is high, else recovers
        if f <= 1.1 * fmin
            dfdt = 0;
        elseif alpha4 > alp4_pth
            dfdt = eps1 * (fmin - f);
        else
            dfdt = eps2 * (fstd - f);
        end

        dydt = [dpdt; dadt; dalpdt; dfdt];
    end

    % integrate up to the first flare, then flare by flare
    edges = [pts, totT];
    [ts, ys] = ode45(@Bode, tspan(tspan<pts(1)), [p_init; a_init; alpha4_init; f_init], options);
    tspan_out = ts;  y = ys;
    for k = 1:numel(pts)
        y0 = y(end,:);
        y0(1) = y0(1) + pv;                                   % the flare
        gate = 1;
        seg = tspan(tspan>=edges(k) & tspan<edges(k+1));
        [tk, yk] = ode45(@Bode, seg, y0, options);
        tspan_out = [tspan_out; tk];  y = [y; yk];
    end
    tspan = tspan_out;
end
