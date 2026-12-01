%simulates a pulse traveling along a string with a lot of masses (close
%enough to the continuous wave equation) and saves the animation. the
%actuator sends one b-spline pulse in from the right end and it bounces
%back and forth between the two ends at the wave speed c = sqrt(Tf/rho)
function run_traveling_wave_animation()
    close all;

    %pdf says somewhere between 200 and 500 masses is close to continuous
    num_masses = 300;

    %same string as the other animations, the forcing gets swapped for
    %the pulse right after
    string_params = define_string_params(num_masses,0,0);
    L = string_params.L;

    %no damping for this one. even the 0.001 from the resonance runs is
    %c/dx = 0.3 with 300 masses, and the pulse shrinks a lot after a few
    %bounces
    string_params.c = 0;

    %boundary condition u(L,t) = uf(t) is the b-spline pulse from the pdf.
    %w is how long the actuator takes to make the pulse, h is how high it goes
    pulse_width = 0.3;
    pulse_height = 0.15;
    string_params.Uf_func = @(t_in) b_spline_pulse(t_in,pulse_width,pulse_height);
    string_params.dUfdt_func = @(t_in) b_spline_pulse_derivative(t_in,pulse_width,pulse_height);

    %wave speed (eqn 39), rho = M/L is the mass per length of the string
    rho = string_params.M/L;
    wave_speed = sqrt(string_params.Tf/rho);

    %4 round trips (down and back is 2L/c) plus the time to make the pulse
    num_round_trips = 4;
    tspan = [0, num_round_trips*2*L/wave_speed + pulse_width];

    %RK4 goes unstable once h*omega is past about 2.8, and with 300 masses
    %the fastest mode is way faster than in the 5 mass runs (around 600).
    %h = 1/omega_max keeps h*omega_max at 1
    [~,omega_n] = compute_string_modes(string_params);
    h_ref = 1/max(omega_n);

    %load string_params into rate function
    my_rate_func = @(t_in,V_in) string_rate_func01(t_in,V_in,string_params);

    %initial conditions, u(x,0) = 0 and du/dt(x,0) = 0 (eqn 48)
    U0 = zeros(num_masses,1);
    dUdt0 = zeros(num_masses,1);
    V0 = [U0;dUdt0];

    %run the integration
    RK4 = define_rk4();
    [tlist,Vlist,h_avg,num_evals] = explicit_RK_fixed_step_integration(my_rate_func,tspan,V0,h_ref,RK4);
    fprintf('omega_max = %.1f, %d steps, h_avg = %.5f, %d rate function calls\n', ...
        max(omega_n),length(tlist)-1,h_avg,num_evals);

    %the pulse crosses the whole string in 1 time unit, which goes by
    %pretty fast in real time, so the video plays at half speed
    frame_rate = 60;
    playback_speed = 0.5;
    t_frames = (tspan(1):playback_speed/frame_rate:tspan(2))';
    V_frames = interp1(tlist,Vlist,t_frames);

    %tracking line for every frame. before t = w/2 the middle of the pulse
    %hasn't made it onto the string yet, so the line just waits at x = L
    x_track = zeros(size(t_frames));
    for i = 1:length(t_frames)
        x_track(i) = compute_tracking_line(t_frames(i),wave_speed,pulse_width,L);
    end
    x_track(t_frames < pulse_width/2) = L;

    %check that the pulse is really moving at c. the biggest |u| in each
    %frame is the peak of the pulse, so compare where it is to the line.
    %skips the frames where the pulse is bouncing off an end, it's folded
    %on top of itself there so the peak isn't really in one spot
    xlist = linspace(0,L,num_masses+2);
    x_masses = xlist(2:(num_masses+1));
    [~,peak_idx] = max(abs(V_frames(:,1:num_masses)),[],2);
    x_peak = x_masses(peak_idx)';
    check = t_frames > pulse_width & x_track > 0.1*L & x_track < 0.9*L;
    fprintf('pulse peak vs tracking line: max difference = %.4f (mass spacing dx = %.4f)\n', ...
        max(abs(x_peak(check)-x_track(check))),string_params.dx);

    %speed from a straight line fit on the first trip across
    first_pass = check & t_frames < pulse_width/2 + L/wave_speed;
    speed_fit = polyfit(t_frames(first_pass),x_peak(first_pass),1);
    fprintf('measured pulse speed (first pass) = %.4f, c = sqrt(Tf/rho) = %.4f\n',-speed_fit(1),wave_speed);

    %how much of the pulse is left after all the bounces
    U_list = Vlist(:,1:num_masses);
    last_trip = tlist > tspan(2) - 2*L/wave_speed;
    fprintf('pulse height: h = %.3f, biggest |u| on the last round trip = %.4f\n', ...
        pulse_height,max(max(abs(U_list(last_trip,:)))));

    %axes are set from the biggest displacement in the whole run so they
    %stay put, extra room so the time stamp fits under the pulse
    y_max = 1.6*max(max(abs(U_list)));

    %saves the video one folder up (right outside the repo) with the
    %other report figures
    fig_dir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'Assignment 6 Report Figures');
    if ~exist(fig_dir,'dir')
        mkdir(fig_dir);
    end
    input_fname = fullfile(fig_dir,'traveling_wave_animation.mp4');

    writerObj = VideoWriter(input_fname,'MPEG-4');
    writerObj.FrameRate = frame_rate;
    writerObj.Quality = 100;
    open(writerObj);

    %initialize the current figure and save as object
    fig1 = figure(1);

    %this is the critical line that forces the video to be high quality
    %1920 x 1080 so it uploads to youtube as 1080p
    set(fig1,'units','pixels','position',[0 0 1920 1080]);
    set(fig1,'color','w');

    %same as string_simulation, print at the paper size so the frames are
    %exactly 1920 x 1080 even on the small laptop screen
    set(fig1,'PaperUnits','inches','PaperPosition',[0 0 19.2 10.8]);

    string_drawing = initialize_string_drawing(string_params,y_max);

    %300 masses is way too many to draw as circles, they just blur into a
    %thick line, so only the string itself gets drawn
    set(string_drawing.masses,'Visible','off');

    %dashed line that moves at exactly c, the pulse should stay centered on it
    track_line = plot([L,L],[-y_max,y_max],'--','Color',[0 .25 .85],'LineWidth',2.5);

    title({sprintf('Traveling Wave on a String (%d Masses, No Damping, Video at Half Speed)',num_masses), ...
        sprintf('B-Spline Pulse From the Actuator, Wave Speed $c = \\sqrt{T_f/\\rho}$ = %.3f',wave_speed)}, ...
        'Interpreter','latex','FontSize',28);

    legend([string_drawing.string_line,track_line,string_drawing.ends, ...
        string_drawing.wall,string_drawing.actuator,string_drawing.equilibrium], ...
        {'String, $u(x,t)$','Tracking line moving at $c$','String endpoints, $u_0$ and $u_f(t)$', ...
        'Fixed wall','Linear actuator, $u_f(t)$ (pulse)','Equilibrium, $u = 0$'}, ...
        'Interpreter','latex','Location','southoutside','NumColumns',3,'FontSize',18);

    for i = 1:length(t_frames)
        U = V_frames(i,1:num_masses)';
        Uf = string_params.Uf_func(t_frames(i));
        update_string_drawing(string_drawing,U,Uf,t_frames(i));
        set(track_line,'xdata',[x_track(i),x_track(i)]);
        drawnow;

        %capture a frame (what is currently plotted)
        current_frame = print(fig1,'-RGBImage','-r100','-opengl');

        %write the frame to the video
        writeVideo(writerObj,current_frame);
    end

    %must call close after all frames are written to save the video
    close(writerObj);
end
