classdef Interaction < ni.glm.predictor.Predictor
	properties (Access = public)
		predictor(1,2)		string = ["condition1", "condition2"]
	end

	methods
		function this = Interaction (varargin)
			if ~nargin
				varargin = {'interaction'};
			end
			this = this@ni.glm.predictor.Predictor(ni.glm.predictor.PredictorType.Interaction, varargin{:});
		end
	end

	methods (Access = protected)
		function column = getFmriModel (this, ~, column)
			predictors = [column.predictor];
			[~, idx] = ismember(this.predictor, [predictors.name]);
			isSeed = [predictors(idx).type] == ni.glm.predictor.PredictorType.Seed;
			value = [column(idx).value];
			column = [];
		end
	end
end


function ppi = compute_ppi (D, type, seed, object)
	update(D.glm, 2);
	SPM    = D.glm.SPM;
	RT     = SPM.xY.RT;
	dt     = SPM.xBF.dt;
	NT     = round(RT/dt);
	hrf    = spm_hrf(dt);	% create basis functions and hrf in scan time and microtime
	n      = size(seed,2);
	ppi    = zeros(sum(SPM.nscan),0);

	switch type
		case 'parameter'
			j = find(object == '.');
			if ~any(j), return; end
			object = {object(1:j-1), object(j+1:end)};
	end

	for s=1:length(SPM.Sess)
		N   = SPM.nscan(s);
		k   = 1:NT:N*NT;              % microtime to scan time indices
		sobject = [];

		switch type
			case 'seed'			% physio-physio
				sobject = object(SPM.Sess(s).row,:);

			case 'trial'		% psycho-physio
				j = strcmp(object, arrayfun(@(x)x.name{1}, SPM.Sess(s).U, 'UniformOutput', false));
				if any(j)
					sobject = SPM.Sess(s).U(j).u(33:end, 1);
				end
				sobject = full(sobject);

			case 'parameter'	% psycho-physio
				j = strcmp(object{1}, arrayfun(@(x)x.name{1}, SPM.Sess(s).U, 'UniformOutput', false));
				if any(j)
					j2 = strcmp(object{2}, {SPM.Sess(s).U(j).P.name});
					if any(j2)
						sobject = SPM.Sess(s).U(j).u(33:end, sum([SPM.Sess(s).U(j).P(1:j2-1).h]) + (1:SPM.Sess(s).U(j).P(j2).h));
					end
				end
				sobject = full(sobject);

			case 'regressor'	% physio-physio
				j = strcmp(object, SPM.Sess(s).C.name);
				sobject = SPM.Sess(s).C.C(:,j);
		end

		if isempty(sobject), continue; end

		% create convolved explanatory {Hxb} variables in scan time
		%-------------------------------------------------------------------------
		xb    = spm_dctmtx(N*NT + 128,N);
		Hxb   = zeros(N,N);
		for i = 1:N
			Hx       = conv(xb(:,i),hrf);
			Hxb(:,i) = Hx(k + 128);
		end
		xb    = xb(129:end,:);

		% get confounds (in scan time) and constant term
		%-------------------------------------------------------------------------

		% confounds
		%-----------------------------------------------------------------------
		%X0     = G.SPM.xX.xKXs.X(:,[G.SPM.xX.iB G.SPM.xX.iG]);
		%X0     = X0(G.SPM.Sess(s).row,:);

		% and add session-specific filter confounds
		%-----------------------------------------------------------------------
		%X0     = [X0 G.SPM.xX.K(s).X0]; %#ok<AGROW>

		% Remove null space of X0
		%-----------------------------------------------------------------------
		%X0     = X0(:,~~any(X0));
		X0     = SPM.xX.K(s).X0;
		M      = size(X0,2);

		% specify covariance components; assume neuronal response is white
		% treating confounds as fixed effects
		%-------------------------------------------------------------------------
		Q      = speye(N,N)*N/trace(Hxb'*Hxb);
		Q      = blkdiag(Q, speye(M,M)*1e6  );

		% get whitening matrix (NB: confounds have already been whitened)
		%-------------------------------------------------------------------------
		W      = SPM.xX.W(SPM.Sess(s).row,SPM.Sess(s).row);

		% create structure for spm_PEB
		%-------------------------------------------------------------------------
		P{1}.X = [W*Hxb X0];        % Design matrix for lowest level
		P{1}.C = speye(N,N)/4;      % i.i.d assumptions
		P{2}.X = sparse(N + M,1);   % Design matrix for parameters (0's)
		P{2}.C = Q;

		% COMPUTE PSYCHOPHYSIOLOGIC INTERACTIONS
		% use basis set in microtime
		%---------------------------------------------------------------------
		% get parameter estimates and neural signal; beta (C) is in scan time
		% This clever trick allows us to compute the betas in scan time which is
		% much quicker than with the large microtime vectors. Then the betas
		% are applied to a microtime basis set generating the correct neural
		% activity to convolve with the psychological variable in mircrotime
		%---------------------------------------------------------------------
		for i=1:n
			C       = spm_PEB(seed(SPM.Sess(s).row,i),P);
			C       = xb*C{2}.E(1:N);
			xn(:,i) = spm_detrend(C); %#ok<AGROW>
		end

		switch type
			case {'trial','parameter'}	% psycho-physio

				% setup psychological variable
				%---------------------------------------------------------------------
				% PSY = spm_detrend(PSY);  <- removed centering of psych variable
				% prior to multiplication with xn. Based on discussion with Karl
				% and Donald McLaren.

				for j=1:size(sobject,2)

					% multiply psychological variable by neural signal
					%----------------------------------------------------------
					xn   = bsxfun(@times, sobject(:,j), xn);

					% convolve and resample at each scan for bold signal
					%----------------------------------------------------------
					for i=1:n
						ppit(:,i) = conv(xn(:,i), hrf); %#ok<AGROW>
					end
					ppit = ppit((k-1) + SPM.xBF.T0,:);
					ppi(SPM.Sess(s).row,(1:n) + n*(j-1)) = spm_detrend(ppit);
					clear ppit
				end

			case {'regressor','seed'}  % PHYSIOPHYSIOLOGIC INTERACTIONS
				%=====================================================================
				for j=1:size(sobject,2)
					C       = spm_PEB(sobject(:,j),P);
					xn2     = xb*C{2}.E(1:N);
					xn2     = spm_detrend(xn2);

					xn      = bsxfun(@times, xn, xn2);

					% convolve and resample at each scan for bold signal
					%---------------------------------------------------------------------
					for i=1:size(xn,2)
						ppit(:,i) = conv(xn(:,i), hrf);
					end
					ppit    = ppit(k,:);

					% save variables
					%---------------------------------------------------------------------
					ppi(SPM.Sess(s).row,(1:n) + n*(j-1)) = spm_detrend(ppit);
					clear ppit
				end
		end
		clear xn
	end
end
