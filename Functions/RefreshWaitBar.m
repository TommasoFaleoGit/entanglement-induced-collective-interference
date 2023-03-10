function h = RefreshWaitBar(h,hh,TEi,vec1,vec2)

    TE = etime(clock,TEi);
    delta_time = TE/hh;
    est_time = delta_time*(length(vec1)*length(vec2) - hh) + TE;
    het = floor(est_time/3600);
    minet = floor((est_time-het*3600)/60);
    secet = est_time - het*3600 - minet*60;

    riman = est_time - TE;
    hrim = floor(riman/3600);
    minrim = floor((riman - hrim*3600)/60);
    secrim = riman - hrim*3600 - minrim*60;

    if (hrim == 0) && (minrim ~= 0)
        h = waitbar(hh/(length(vec1)*length(vec2)),h,...
            ['rim = ', num2str(minrim,'%.0f'),'m' num2str(secrim,'%.1f'),'s Tot = ',...
            num2str(het,'%.0f'),'h' num2str(minet,'%.0f'),'m' num2str(secet, '%.1f'),'s',' rem. cycles: ',...
        num2str((length(vec1)*length(vec2)) - hh,'%.0f')]);
    elseif (hrim == 0) && (minrim == 0)
        h = waitbar(hh/(length(vec1)*length(vec2)),h,...
            ['rim = ', num2str(secrim,'%.1f'),'s Tot = ',...
            num2str(het,'%.0f'),'h' num2str(minet,'%.0f'),'m' num2str(secet, '%.1f'),'s',' rem. cycles: ',...
            num2str((length(vec1)*length(vec2)) - hh,'%.0f')]);
    else
        h = waitbar(hh/(length(vec1)*length(vec2)),h,...
            ['rim = ', num2str(hrim,'%.0f'),'h' num2str(minrim,'%.0f'),'m' num2str(secrim, '%.1f'),'s Tot = ',...
            num2str(het,'%.0f'),'h' num2str(minet,'%.0f'),'m' num2str(secet, '%.1f'),'s',' rem. cycles: ',...
            num2str((length(vec1)*length(vec2)) - hh,'%.0f')]);
    end
end