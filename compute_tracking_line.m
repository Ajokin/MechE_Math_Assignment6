%finds the x-coord of the tracking line that follows the center of the
%pulse moving at the wave speed (from the blurb in the assignment pdf)
%INPUTS:
%t: current time
%c: wave speed
%w: pulse width (in time)
%L: string length
%OUTPUTS:
%x: x-coord of the tracking line
function x = compute_tracking_line(t,c,w,L)
    %the middle of the pulse leaves the actuator at t = w/2 and heads
    %left at speed c
    x = L-c*t+.5*w*c;

    %bouncing back and forth between the two ends is the same as going
    %around a loop that's 2L long and folding it in half
    x = mod(x,2*L);
    if x > L
        x = 2*L - x;
    end
end
