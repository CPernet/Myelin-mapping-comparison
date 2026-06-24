function qc_histogram_noddi(subID)

bidsDerivFolder = '/indirect/bidsderiv/BrainDrugs-Depression/';
noddiFolder = fullfile(bidsDerivFolder,...
    'pipeline-QSIRecon_version-1.1.1_NODDI/derivatives/qsirecon-NODDI');

subFolder = fullfile(noddiFolder,subID,'dwi');

maps = {'icvf','od','isovf'};
binNumber = 20;
for m = 1:length(maps)

    mapName = maps{m};

    fprintf('\n===== Histogram QC: %s =====\n', upper(mapName));

    % source map
    srcPath = fullfile(subFolder,...
        sprintf('%s_acq-mb_space-ACPC_model-noddi_param-%s_dwimap.nii.gz',subID,mapName));

    % upsampled map
    upPath = fullfile(subFolder,...
        sprintf('%s_acq-mb_space-ACPC_model-noddi_param-%s_desc-upsampled1mm_dwimap.nii.gz',subID,mapName));

    % unzip
    src = gunzip(srcPath); src = src{1};
    up  = gunzip(upPath);  up  = up{1};

    % load volumes
    Vsrc = spm_vol(src);
    Vup  = spm_vol(up);

    srcVol = spm_read_vols(Vsrc);
    upVol  = spm_read_vols(Vup);

    % remove zeros + NaN
    srcVals = srcVol(~isnan(srcVol) & srcVol~=0);
    upVals  = upVol(~isnan(upVol) & upVol~=0);

    % compute statistics
    fprintf('Mean (source): %.6f\n', mean(srcVals));
    fprintf('Mean (upsampled): %.6f\n', mean(upVals));

    fprintf('Std (source): %.6f\n', std(srcVals));
    fprintf('Std (upsampled): %.6f\n', std(upVals));

    fprintf('Min (source): %.6f\n', min(srcVals));
    fprintf('Min (upsampled): %.6f\n', min(upVals));

    fprintf('Max (source): %.6f\n', max(srcVals));
    fprintf('Max (upsampled): %.6f\n', max(upVals));

    % histogram comparison
    figure;
    histogram(srcVals,binNumber,'Normalization','pdf');
    hold on
    histogram(upVals,binNumber,'Normalization','pdf');
    legend('Source','Upsampled');
    title(sprintf('%s histogram comparison',upper(mapName)));
    xlabel('Value');
    ylabel('Density');
    grid on

    % optional KS test (distribution difference)
    [h,p] = kstest2(srcVals,upVals);
    fprintf('KS test p-value: %.6f\n',p);

    % clean up
    delete(src);
    delete(up);

end
end