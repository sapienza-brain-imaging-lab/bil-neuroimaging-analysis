classdef results < ni.results.Results
	methods (Access = public, Static)
		function results = load (resultsDir)
			arguments
				resultsDir(1,1)	string {mustBeFolder}
			end

			resultsDir = io.abspath(resultsDir);
			fname = fullfile(resultsDir, "SPM.mat");
			assert(isfile(fname), 'This directory does not contain an SPM.mat file.');

			SPM = load(fname);
			SPM = SPM.SPM;
			SPM.swd = resultsDir;
			results = ni.spm12.results(SPM);
		end
	end

	methods (Access = public)
		function this = results (SPM)
			arguments
				SPM(1,1)	struct
			end
			
			spmDirectory = io.abspath(SPM.swd);
			[directory, fileName, e] = fileparts(spmDirectory);
			fileName = fileName + e;
			surfRef = ni.spm12.surfref.load(SPM.xVol);
			if isempty(surfRef)
				smoothness.Rvol = SPM.xVol.R;
				smoothness.FWHMvol = SPM.xVol.FWHM;
				smoothness.V2Rvol = 1 / prod(smoothness.FWHMvol(SPM.xVol.DIM > 1));
				smoothness.Rsrf = [];
				smoothness.FWHMsrf = [];
				smoothness.V2Rsrf = [];
				smoothness.SSR = [];
			else
				smoothness.Rvol = [];
				smoothness.FWHMvol = [];
				smoothness.V2Rvol = [];
				smoothness.Rsrf = SPM.xVol.R;
				smoothness.FWHMsrf = SPM.xVol.FWHM;
				smoothness.V2Rsrf = 1 / prod(smoothness.FWHMsrf(1:3));
				smoothness.SSR = [];
			end
			
			if isfield(SPM, 'glm') && isa(SPM.glm, 'ni.glm.Glm')
				glm	= SPM.glm;
			elseif isfield(SPM, 'Sess')
				glm	= spmFmriParadigm(SPM);
			else
				error("SPM second-level GLMs are not supported yet.");
			end

			beta = ni.spm12.internal.vol2dataset(SPM.Vbeta(:), ...
				'xyz',					SPM.xVol.XYZ, ...
				'surface',				surfRef, ...
				'directory',			spmDirectory);
			resMS = ni.spm12.internal.vol2dataset(SPM.VResMS, ...
				'xyz',					SPM.xVol.XYZ, ...
				'surface',				surfRef, ...
				'directory',			spmDirectory);
			g = SPM.xGX.rg;
			gSF = SPM.xGX.gSF;
			if isfield(SPM, 'Sess')
				dataset = ni.spm12.internal.vol2dataset(SPM.xY.VY, ...
					'xyz',				SPM.xVol.XYZ, ...
					'surface',			surfRef, ...
					'repetitionTime',	SPM.xY.RT, ...
					'directory',		spmDirectory);
				xGX = cell(length(SPM.Sess), 2);
				for i=1:length(SPM.Sess)
					xGX{i,1} = g(SPM.Sess(i).row);
					xGX{i,2} = gSF(SPM.Sess(i).row);
				end
				g = xGX(:,1);
				gSF = xGX(:,2);
				clear xGX
			else
				dataset = ni.spm12.internal.vol2dataset(SPM.xY.VY, ...
					'xyz',				SPM.xVol.XYZ, ...
					'surface',			surfRef, ...
					'directory',		spmDirectory);
			end
			rpv = ni.spm12.internal.vol2dataset(SPM.xVol.VRpv, ...
				'xyz',				SPM.xVol.XYZ, ...
				'surface',			surfRef, ...
				'directory',		spmDirectory);
			rpv = value(rpv.data);

			this = this@ni.results.Results(glm, dataset, g, gSF, beta, resMS, SPM.xX, SPM.xVi, smoothness, rpv);
			this.directory = directory;
			this.fileName = fileName;

			if ~isempty(SPM.xCon)
				this.designMatrix = ni.spm12.results.convertContrasts(this.designMatrix, SPM.xCon);
			end
		end
	end

	methods (Access = private, Static)
		function dm = convertContrasts (dm, xCon)
			% Contrasts of SPM have a weight for each column of the design
			% matrix: here, a column has the same weight in all sessions
			effect = dm.effects;
			name = [effect.name];
			index = [effect.index];
			C = [effectsOfInterest(dm), dummyContrasts(dm), dm.contrast];
			numExisting = length(C);
			for i=1:length(xCon)
				c = xCon(i).c';
				weight = cellfun(@(j)sum(c(:,j), 2), index, 'UniformOutput', false);
				same = cellfun(@(j)all(abs(c(:,j) - mean(c(:,j), 2)) < 1e-10, 'all'), index);
				existing = C(string([C.name]) == xCon(i).name);
				if xCon(i).name == "effects of interest"
					continue;
				elseif ~isempty(existing)
					if ~isequal(size(c), size(existing.coefficient)) || norm(c / norm(c) - existing.coefficient / norm(existing.coefficient)) > 1e-10
						log.warn('Contrast "%s" of SPM is skipped: another contrast has the same name.', xCon(i).name);
					end
				elseif ~all(same)
					log.warn('Contrast "%s" of SPM is skipped: its weights differ between sessions.', xCon(i).name);
				else
					weight = [weight{:}];
					j = any(weight, 1);
					C(end+1) = ni.glm.contrast.Contrast(xCon(i).name, xCon(i).STAT, name(j), weight(:,j)); %#ok<AGROW>
					C(end).coefficient = c;
				end
			end
			dm.contrast = [dm.contrast, C(numExisting+1:end)];
		end
	end

	methods (Access = protected)
		function arg = saveHook (~, arg)
			arg.data = true;
			arg.surface = true;
		end
	end
end

function dm = spmFmriParadigm (SPM)
	B = repmat(ni.glm.dm.Block, size(SPM.Sess));
	switch SPM.xBF.name
		case 'hrf'
			bf = ni.glm.bf.CanonicalHRF(false, false);
		case 'hrf (with time derivative)'
			bf = ni.glm.bf.CanonicalHRF(true, false);
		case 'hrf (with time and dispersion derivatives)'
			bf = ni.glm.bf.CanonicalHRF(true, true);
		case 'Fourier set'
			bf = ni.glm.bf.FourierSet(SPM.xBF.length, SPM.xBF.order);
		case 'Fourier set (Hanning)'
			bf = ni.glm.bf.HanningFourierSet(SPM.xBF.length, SPM.xBF.order);
		case 'Finite Impulse Response'
			bf = ni.glm.bf.FiniteImpulseResponse(SPM.xBF.length, SPM.xBF.order);
		case 'Gamma functions'
			bf = ni.glm.bf.GammaFunctions(SPM.xBF.length, SPM.xBF.order);
	end

	P = ni.glm.fmri.Paradigm;
	for i=1:length(B)
		B(i).name = "Sn(" + i + ")";

		% Conditions and parameters
		val = SPM.xX.X(SPM.Sess(i).row, SPM.Sess(i).col);
		for j=1:length(SPM.Sess(i).U)
			C = ni.glm.predictor.Condition(SPM.Sess(i).U(j).name{1});
			C.basisFunction = deal(bf);
			B(i) = addColumn(B(i), C, val(:,SPM.Sess(i).Fc(j).i(SPM.Sess(i).Fc(j).p == 1)));
			if ~isscalar(SPM.Sess(i).U(j).P) || ~strcmp(SPM.Sess(i).U(j).P.name, 'none')
				C.parameter = {SPM.Sess(i).U(j).P.name};
				order = {SPM.Sess(i).U(j).P.h};
				[C.parameter.order] = order{:};
				modulation = modulations(C);
				for k=1:length(modulation)
					B(i) = addColumn(B(i), modulation(k), val(:,SPM.Sess(i).Fc(j).i(SPM.Sess(i).Fc(j).p == k+1)));
				end
			end
			if ~any(string([P.condition.name]) == C.name)
				P.condition(end+1) = C;
			end
		end
		
		% Regressors
		col = SPM.Sess(i).col;
		col([SPM.Sess(i).Fc.i]) = [];
		if ~isempty(col)
			ofInterest = false(size(col));
			ofInterest(ismember(col, SPM.xX.iC)) = true;
			R = ni.glm.predictor.RegressorSet(SPM.xX.name(col), 'ofInterest', ofInterest);
			for j=1:length(R)
				B(i) = addColumn(B(i), R(j), SPM.xX.X(SPM.Sess(i).row, col(j)));
			end
			ex = ismember([R.name], string([P.regressor.name]));
			P.regressor = [P.regressor, R(~ex)];
		end

		B(i) = addColumn(B(i), ni.glm.predictor.ConstantTerm, ones(SPM.nscan(i),1));
	end

	% Other columns (this should not happen, but older versions of fMRIproject
	% apparently add columns of regressors of no interest without assigning
	% them to any session)
	col = 1:size(SPM.xX.X,2);
	col(ismember(col, [SPM.Sess.col, SPM.xX.iB])) = [];
	if ~isempty(col)
		rows = cumsum([B.numRows]);
		for i=1:length(col)
			sess = find(SPM.xX.X(:,col(i)) ~= 0, 1);
			sess = find(sess <= rows, 1);
			R = ni.glm.predictor.RegressorSet(SPM.xX.name(col(i)), 'ofInterest', false);
			B(sess) = addColumn(B(sess), R, SPM.xX.X(SPM.Sess(sess).row, col(i)));
		end
	end

	dm = ni.glm.dm.DesignMatrix(B);
	dm = setupYscale(dm, 0, SPM.xY.RT);
end
