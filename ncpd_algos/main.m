%% Plot the median convergence curve after getting the results o1,o2,o3
[o1chop,o2chop,o3chop]=multiChop(o1,o2,o3);
[fmin_i,emin_i,fmin_all,emin_all] = getMin(o1chop,o2chop,o3chop);
[o1re,o2re,o3re] = multiGetResult(fmin_i, emin_i, 0.1, o1chop,o2chop,o3chop);
median_plot(o1re,o2re,o3re,legendNames=algorithms)
