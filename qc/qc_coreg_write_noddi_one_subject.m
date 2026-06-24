function qc_coreg_write_noddi_one_subject(subID)
% QC coregistration of upsampled NODDI maps to ACPC T1 reference
% Runs SPM coreg ESTWRITE separately for OD and ICVF on copies,
% writes QC coregistered files, and reports estimated transform.

    spm('defaults','fmri');
    spm_jobman('initcfg');


    bidsDerivFolder = '/indirect/bidsderiv/BrainDrugs-Depression/';
    pathToT1Folder  = fullfile(bidsDerivFolder,'pipeline-QSIPrep_version-1.1.1');
    pathToNoddi     = fullfile(bidsDerivFolder,'pipeline-QSIRecon_version-1.1.1_NODDI/derivatives/qsirecon-NODDI');

    refPath = fullfile(pathToT1Folder, subID, 'anat', ...
        sprintf('%s_space-ACPC_desc-preproc_T1w.nii.gz', subID));

    odPath = fullfile(pathToNoddi, subID, 'dwi', ...
        sprintf('%s_acq-mb_space-ACPC_model-noddi_param-od_desc-upsampled1mm_dwimap.nii.gz', subID));

    icvfPath = fullfile(pathToNoddi, subID, 'dwi', ...
        sprintf('%s_acq-mb_space-ACPC_model-noddi_param-icvf_desc-upsampled1mm_dwimap.nii.gz', subID));

    qcOutDir = fullfile(pathToNoddi, subID, 'dwi', 'QC_coreg_to_T1');
    mkdir(qcOutDir);

    fprintf('\n===== QC ESTWRITE: OD =====\n');
    qcOD = run_coreg_estwrite_qc(refPath, odPath, qcOutDir, 'OD');

    fprintf('\n===== QC ESTWRITE: ICVF =====\n');
    qcICVF = run_coreg_estwrite_qc(refPath, icvfPath, qcOutDir, 'ICVF');

    save(fullfile(qcOutDir, sprintf('%s_QC_coreg_results.mat', subID)), 'qcOD', 'qcICVF');

    fprintf('\nSaved QC outputs in:\n%s\n', qcOutDir);
end


function qc = run_coreg_estwrite_qc(refPath, srcPath, qcOutDir, label)

    tmpToDelete = {};

    % unzip if needed
    if endsWith(refPath, '.gz')
        tmp = gunzip(refPath);
        refPath = tmp{1};
        tmpToDelete{end+1} = refPath;
    end

    if endsWith(srcPath, '.gz')
        tmp = gunzip(srcPath);
        srcPath = tmp{1};
        tmpToDelete{end+1} = srcPath;
    end

    if ~exist(refPath,'file')
        error('Reference not found: %s', refPath);
    end
    if ~exist(srcPath,'file')
        error('Source not found: %s', srcPath);
    end

    % -------------------------------------------------
    % work on a copy, not original
    % -------------------------------------------------
    [~, srcName, srcExt] = fileparts(srcPath);
    qcSrcPath = fullfile(qcOutDir, ['QCtmp_' srcName srcExt]);
    copyfile(srcPath, qcSrcPath);

    cleanupObj = onCleanup(@() local_cleanup(tmpToDelete)); %#ok<NASGU>

    % affine before
    V_before = spm_vol(qcSrcPath);
    M_before = V_before.mat;

    % -------------------------------------------------
    % estimate + reslice
    % -------------------------------------------------
    clear matlabbatch
    matlabbatch{1}.spm.spatial.coreg.estwrite.ref    = {refPath};
    matlabbatch{1}.spm.spatial.coreg.estwrite.source = {qcSrcPath};
    matlabbatch{1}.spm.spatial.coreg.estwrite.other  = {''};

    matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.cost_fun = 'nmi';
    matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.sep      = [4 2];
    matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.tol      = ...
        [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
    matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.fwhm     = [7 7];

    matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.interp   = 4;
    matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.wrap     = [0 0 0];
    matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.mask     = 0;
    matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.prefix   = 'r';

    spm_jobman('run', matlabbatch);

    % -------------------------------------------------
    % affine after estimate
    % -------------------------------------------------
    V_after = spm_vol(qcSrcPath);
    M_after = V_after.mat;
    M_delta = M_after / M_before;

    p = spm_imatrix(M_delta);

    qc.label = label;
    qc.qcSrcPath = qcSrcPath;
    qc.reslicedPath = fullfile(qcOutDir, ['r' get_filename(qcSrcPath)]);
    qc.M_before = M_before;
    qc.M_after  = M_after;
    qc.M_delta  = M_delta;
    qc.translation_mm = p(1:3);
    qc.rotation_rad   = p(4:6);
    qc.rotation_deg   = p(4:6) * 180/pi;
    qc.scale          = p(7:9);
    qc.shear          = p(10:12);

    fprintf('%s written QC resliced file:\n%s\n', label, qc.reslicedPath);
    fprintf('%s translation (mm):\n', label); disp(qc.translation_mm)
    fprintf('%s rotation (deg):\n', label);   disp(qc.rotation_deg)
    fprintf('%s scale:\n', label);            disp(qc.scale)
    fprintf('%s shear:\n', label);            disp(qc.shear)

    % -------------------------------------------------
    % also write a difference image: resliced QC minus input upsampled
    % -------------------------------------------------
    if exist(qc.reslicedPath,'file')
        V_in  = spm_vol(srcPath);
        Y_in  = spm_read_vols(V_in);

        V_out = spm_vol(qc.reslicedPath);
        Y_out = spm_read_vols(V_out);

        if isequal(size(Y_in), size(Y_out))
            Y_diff = Y_out - Y_in;
            V_diff = V_out;
            V_diff.fname = fullfile(qcOutDir, sprintf('%s_desc-coregQCdiff.nii', lower(label)));
            V_diff.descrip = sprintf('%s QC difference image: coreg_written - input_upsampled', label);
            spm_write_vol(V_diff, Y_diff);
            qc.diffPath = V_diff.fname;
            fprintf('%s difference image written:\n%s\n', label, qc.diffPath);
        else
            qc.diffPath = '';
            warning('%s input and resliced output have different dimensions, no difference image written.', label);
        end
    else
        qc.diffPath = '';
    end
end


function local_cleanup(tmpToDelete)
    for k = 1:numel(tmpToDelete)
        if exist(tmpToDelete{k},'file')
            delete(tmpToDelete{k});
        end
    end
end

function f = get_filename(p)
    [~,n,e] = fileparts(p);
    f = [n e];
end