classdef (Abstract) BasicGlm < ni.glm.Glm
	properties (GetAccess = public, SetAccess = immutable)
		designType(1,1)		ni.glm.basic.BasicDesignType = ni.glm.basic.BasicDesignType.OneSampleTTest
	end

	properties (GetAccess = protected, SetAccess = private)
		prImage(:,:)		ni.reference.dataset.Map
	end

	methods
		function this = BasicGlm (type, options)
			arguments
				type(1,1)		ni.glm.basic.BasicDesignType
				options(1,1)	ni.glm.GlmOptions = ni.glm.GlmOptions
			end

			this = this@ni.glm.Glm(options);
			this.designType = type;
		end
	end

	methods (Access = protected)
		function options = checkOptions (this, options)
			arguments
				this(1,1)		ni.glm.Glm %#ok<INUSA>
				options(1,1)	ni.glm.GlmOptions
			end

			options.volumeGlobalThreshold = 0;
		end

		function data = getData (this)
			data = this.prImage;
		end

		function setData (this, data)
			if length(data) > 1
				%if ~sameSpace(getDataset(data))
				%	error('ni:data:combine', 'These datasets cannot be combined because they have different dimensions.');
				%end
			end
			this.prImage = data;
			designChanged(this);
		end

		function SPM = glm2spm (this, I, jobCov, arg)
			% The following is modified from spm_run_factorial_design.m
			% Will Penny
			% $Id: spm_run_factorial_design.m 7739 2019-12-02 14:00:18Z guillaume $
			
			nScan = size(I,1);

			%-Covariate partition(s): interest (C) & nuisance (G) excluding global
			%==========================================================================
			dstr = {'covariate','nuisance variable'};
			C  = []; Cnames = {};                 %-Covariate DesMtx partitions & names
			G  = []; Gnames = {};

			xC = [];                              %-Struct array to hold raw covariates

			%-Covariates
			%--------------------------------------------------------------------------
			nc = length(jobCov);                 %-Number of covariates
			for i=1:nc

				c      = jobCov(i).c;
				cname  = jobCov(i).cname;
				rc     = c;                       %-Save covariate value
				rcname = cname;                   %-Save covariate name
				if jobCov(i).iCFI==1
					iCFI=1;
				else
					% SPMs internal factor numbers are 1 higher than specified in user
					% interface as, internally, the first factor is always `replication'
					iCFI = jobCov(i).iCFI+1;
				end
				switch jobCov(i).iCC
					case 1
						iCC = 1;
					case {2,3,4}
						iCC = jobCov(i).iCC + 1;
					otherwise
						iCC = jobCov(i).iCC + 3;
				end

				%-Centre within factor levels as appropriate
				if any(iCC == (1:7))
					c = c - spm_meanby(c,eval(CCforms{iCC}));
				end

				%-Do any interaction (only for single covariate vectors)
				%----------------------------------------------------------------------
				if iCFI > 1                       %-(NB:iCFI=1 if size(c,2)>1)
					tI        = [eval(CFIforms{iCFI,1}),c];
					tConst    = CFIforms{iCFI,2};
					tFnames   = [eval(CFIforms{iCFI,3}),{cname}];
					[c,cname] = spm_DesMtx(tI,tConst,tFnames);
				elseif size(c,2)>1                %-Design matrix block
					[null,cname] = spm_DesMtx(c,'X',cname);
				else
					cname     = {cname};
				end

				%-Store raw covariate details in xC struct for reference
				%-Pack c into appropriate DesMtx partition
				%----------------------------------------------------------------------
				%-Construct description string for covariate
				str = {sprintf('%s',rcname)};
				if size(rc,2)>1, str = {sprintf('%s (block of %d covariates)',...
						str{:},size(rc,2))}; end
				if iCC < 8, str=[str;{['used centered ',sCC{iCC}]}]; end
				if iCFI> 1, str=[str;{['fitted as interaction ',sCFI{iCFI}]}]; end

				typ = 1;
				tmp = struct(...
					'rc',   rc,    'rcname', rcname,...
					'c',    c,     'cname',  {cname},...
					'iCC',  iCC,   'iCFI',   iCFI,...
					'type', typ,...
					'cols', [1:size(c,2)] + size([H,C],2) + size([B,G],2)*min(typ-1,1),...
					'descrip', {str});
				if isempty(xC), xC = tmp; else xC = [xC,tmp]; end
				C     = [C,c];
				Cnames = [Cnames; cname];

			end
			clear c tI tConst tFnames


			%==========================================================================
			% - C O N F I G U R E   D E S I G N -
			%==========================================================================

			%-Images & image info: Map Y image files and check consistency of
			% dimensions and orientation / voxel size
			%==========================================================================
			fprintf('%-40s: ','Mapping files')                                      %-#
			VY    = spm_data_hdr_read(char(P));

			%-Check compatibility of images
			%--------------------------------------------------------------------------
			spm_check_orientations(VY);

			fprintf('%30s\n','...done')                                             %-#


			%-Global values, scaling and global normalisation
			%==========================================================================
			%-Compute global values
			%--------------------------------------------------------------------------
			switch char(fieldnames(job.globalc))
				case 'g_omit',
					iGXcalc = 1;
				case 'g_user',
					iGXcalc = 2;
				case 'g_mean',
					iGXcalc = 3;
			end

			switch job.globalm.glonorm
				case 1,
					iGloNorm = 9;
				case 2,
					iGloNorm = 8;
				case 3,
					iGloNorm = 1;
			end
			if factor(1).levels > 1
				% Override if factor-specific ANCOVA has been specified
				for i=1:length(factor)
					if factor(i).ancova
						iGloNorm=i+2;
					end
				end
			end

			%-Analysis threshold mask
			%--------------------------------------------------------------------------
			%-Work out available options:
			% -Inf=>None, real=>absolute, complex=>proportional, (i.e. times global)
			M_T = -Inf;
			switch char(fieldnames(job.masking.tm)),
				case 'tma',
					% Absolute
					M_T = job.masking.tm.tma.athresh;
				case 'tmr',
					% Relative
					M_T = job.masking.tm.tmr.rthresh*sqrt(-1);
					% Need to force calculation of globals
					if iGXcalc~=2, iGXcalc=3; end
				case 'tm_none'
					% None
					M_T = -Inf;
			end

			if iGXcalc==1 && (any(iGloNorm == [1:5 8]) || ...
					(factor(1).levels > 1 && any([factor.gmsca])))
				% Over-ride omission of global calculation if we need it
				disp(' ');
				disp('SPM needs estimates of global activity.');
				disp('But you have specified to omit this computation.');
				disp('SPM has overridden this omission and will automatically compute ');
				disp('globals as the mean value of within brain voxels.');
				disp(' ');
				iGXcalc = 3;
			end
			sGXcalc = sGXcalc{iGXcalc};

			switch iGXcalc,
				case 1
					%-Don't compute => no GMsca (iGMsca==9) or GloNorm (iGloNorm==9)
					g = [];
				case 2
					%-User specified globals
					g = job.globalc.g_user.global_uval;
				case 3
					%-Compute as mean voxel value (within per image fullmean/8 mask)
					g = zeros(nScan,1);
					fprintf('%-40s: %30s','Calculating globals',' ')                %-#
					for i = 1:nScan
						str = sprintf('%3d/%-3d',i,nScan);
						fprintf('%s%30s',repmat(sprintf('\b'),1,30),str)            %-#
						g(i) = spm_global(VY(i)); % FIXME % for meshes
					end
					fprintf('%s%30s\n',repmat(sprintf('\b'),1,30),'...done')        %-#
				otherwise
					error('illegal iGXcalc')
			end
			rg = g;

			fprintf('%-40s: ','Design configuration')                               %-#

			%-Grand mean scaling options                                        (GMsca)
			%--------------------------------------------------------------------------
			if iGloNorm==8
				iGMsca=8;   %-grand mean scaling implicit in PropSca GloNorm
			else
				switch char(fieldnames(job.globalm.gmsca))
					case 'gmsca_yes',
						iGMsca=1;
					case 'gmsca_no',
						iGMsca=9;
				end
				if factor(1).levels > 1
					% Over-ride if factor-specific scaling has been specified
					for i=1:numel(factor)
						if factor(i).gmsca
							iGMsca=i+2;
						end
					end
				end
			end

			%-Value for PropSca / GMsca                                            (GM)
			%--------------------------------------------------------------------------
			switch iGMsca,
				case 9                                %-Not scaling (GMsca or PropSca)
					GM = 0;                           %-Set GM to zero when not scaling
				case 1                                %-Ask user value of GM
					GM = job.globalm.gmsca.gmsca_yes.gmscv;
				otherwise
					if iGloNorm==8
						switch char(fieldnames(job.globalm.gmsca))
							case 'gmsca_yes',
								% Proportionally scale to this value
								GM = job.globalm.gmsca.gmsca_yes.gmscv;
							case 'gmsca_no',
								GM = 50;
						end
					else
						% Grand mean scaling by factor eg. scans are scaled so that the
						% mean global value over each level of the factor is set to GM
						GM=50;
					end
			end

			%-If GM is zero then don't GMsca! or PropSca GloNorm
			if GM==0,
				iGMsca=9;
				if iGloNorm==8,
					iGloNorm=9;
				end
			end

			%-Sort out description strings for GloNorm and GMsca
			%--------------------------------------------------------------------------
			sGloNorm = sGloNorm{iGloNorm};
			sGMsca   = sGMsca{iGMsca};
			if iGloNorm==8
				sGloNorm = sprintf('%s to %-4g',sGloNorm,GM);
			elseif iGMsca<8
				sGMsca   = sprintf('%s to %-4g',sGMsca,GM);
			end

			%-Scaling: compute global scaling factors gSF required to implement
			% proportional scaling global normalisation (PropSca) or grand mean
			% scaling (GMsca), as specified by iGMsca (& iGloNorm)
			%--------------------------------------------------------------------------
			switch iGMsca,
				case 8
					%-Proportional scaling global normalisation
					if iGloNorm~=8, error('iGloNorm-iGMsca(8) mismatch for PropSca'), end
					gSF    = GM./g;
					g      = GM*ones(nScan,1);
				case {1,2,3,4,5,6,7}
					%-Grand mean scaling according to iGMsca
					if iGXcalc==1, error('Global calculation option is not appropriate.'), end
					gSF    = GM./spm_meanby(g,eval(CCforms{iGMsca}));
					g      = g.*gSF;
				case 9
					%-No grand mean scaling
					gSF    = ones(nScan,1);
				otherwise
					error('illegal iGMsca')
			end

			%-Apply gSF to memory-mapped scalefactors to implement scaling
			%--------------------------------------------------------------------------
			for i = 1:nScan
				VY(i).pinfo(1:2,:) = VY(i).pinfo(1:2,:)*gSF(i); % FIXME % for meshes
			end

			%-Global centering (for AnCova GloNorm)                                (GC)
			%-If not doing AnCova then GC is irrelevant
			%--------------------------------------------------------------------------
			if ~any(iGloNorm == [1:7])
				iGC = 12;
				gc  = [];
			else
				iGC = 10;
				gc = 0;
			end

			%-AnCova: Construct global nuisance covariates partition (if AnCova)
			%--------------------------------------------------------------------------
			if any(iGloNorm == [1:7])

				%-Centre global covariate as requested
				%----------------------------------------------------------------------
				switch iGC, case {1,2,3,4,5,6,7}    %-Standard sCC options
					gc = spm_meanby(g,eval(CCforms{iGC}));
					case 8                  %-No centering
						gc = 0;
					case 9                  %-User specified centre
						%-gc set above
					case 10                 %-As implied by AnCova option
						gc = spm_meanby(g,eval(CCforms{iGloNorm}));
					case 11                 %-Around GM
						gc = GM;
					otherwise               %-unknown iGC
						error('unexpected iGC value')
				end

				%-AnCova - add scaled centred global to DesMtx `G' partition
				%----------------------------------------------------------------------
				rcname     = 'global';
				tI         = [eval(CFIforms{iGloNorm,1}),g - gc];
				tConst     = CFIforms{iGloNorm,2};
				tFnames    = [eval(CFIforms{iGloNorm,3}),{rcname}];
				[f,gnames]  = spm_DesMtx(tI,tConst,tFnames);
				clear tI tConst tFnames

				%-Save GX info in xC struct for reference
				%----------------------------------------------------------------------
				str     = {sprintf('%s: %s',dstr{2},rcname)};
				if any(iGMsca==[1:7]), str=[str;{['(after ',sGMsca,')']}]; end
				if iGC ~= 8, str=[str;{['used centered ',sCC{iGC}]}]; end
				if iGloNorm > 1
					str=[str;{['fitted as interaction ',sCFI{iGloNorm}]}];
				end
				tmp  = struct(  'rc',rg.*gSF,       'rcname',rcname,...
					'c',f,          'cname' ,{gnames},...
					'iCC',iGC,      'iCFI'  ,iGloNorm,...
					'type',         3,...
					'cols',[1:size(f,2)] + size([H C B G],2),...
					'descrip',      {str}       );

				G = [G,f]; Gnames = [Gnames; gnames];
				if isempty(xC), xC = tmp; else xC = [xC,tmp]; end

			elseif iGloNorm==8 || iGXcalc>1

				%-Globals calculated, but not AnCova: Make a note of globals
				%----------------------------------------------------------------------
				if iGloNorm==8
					str = { 'global values: (used for proportional scaling)';...
						'("raw" unscaled globals shown)'};
				elseif isfinite(M_T) && ~isreal(M_T)
					str = { 'global values: (used to compute analysis threshold)'};
				else
					str = { 'global values: (computed but not used)'};
				end

				rcname ='global';
				tmp     = struct('rc',rg,    'rcname',rcname,...
					'c',{[]},   'cname' ,{{}},...
					'iCC',0,    'iCFI'  ,0,...
					'type',     3,...
					'cols',     {[]},...
					'descrip',  {str}           );

				if isempty(xC), xC = tmp; else xC = [xC,tmp]; end
			end

			%-Save info on global calculation in xGX structure
			%--------------------------------------------------------------------------
			xGX = struct(...
				'iGXcalc', iGXcalc,  'sGXcalc', sGXcalc,  'rg',rg,...
				'iGMsca',  iGMsca,   'sGMsca',  sGMsca,   'GM',GM,    'gSF',gSF,...
				'iGC',     iGC,      'sGC',     sCC{iGC}, 'gc',gc,...
				'iGloNorm',iGloNorm, 'sGloNorm',sGloNorm);

			%-Make a description string
			%--------------------------------------------------------------------------
			if isinf(M_T)
				xsM.Analysis_threshold = 'None (-Inf)';
			elseif isreal(M_T)
				xsM.Analysis_threshold = sprintf('images thresholded at %6g',M_T);
			else
				xsM.Analysis_threshold = sprintf(['images thresholded at %6g ',...
					'times global'],imag(M_T));
			end

			%-Construct masking information structure and compute actual analysis
			% threshold using scaled globals (rg.*gSF)
			%--------------------------------------------------------------------------
			if isreal(M_T),
				M_TH = M_T  * ones(nScan,1);    %-NB: -Inf is real
			else
				M_TH = imag(M_T) * (rg.*gSF);
			end

			%-Implicit masking: Ignore zero voxels in low data-types?
			%--------------------------------------------------------------------------
			% (Implicit mask is NaN in higher data-types.)
			if ~spm_type(VY(1).dt(1),'nanrep')
				M_I = job.masking.im;  % Implicit mask ?
				if M_I
					xsM.Implicit_masking = 'Yes: zero''s treated as missing';
				else
					xsM.Implicit_masking = 'No';
				end
			else
				M_I = 1;
				xsM.Implicit_masking = 'Yes: NaN''s treated as missing';
			end

			%-Explicit masking
			%--------------------------------------------------------------------------
			if isempty(job.masking.em{:})
				VM = [];
				xsM.Explicit_masking = 'No';
			else
				VM = spm_data_hdr_read(char(job.masking.em));
				xsM.Explicit_masking = 'Yes';
			end

			xM     = struct('T',M_T, 'TH',M_TH, 'I',M_I, 'VM',{VM}, 'xs',xsM);


			%-Construct full design matrix (X), parameter names and structure (xX)
			%==========================================================================
			X      = [H C B G];
			tmp    = cumsum([size(H,2), size(C,2), size(B,2), size(G,2)]);
			xX     = struct(...
				'X',        X,...
				'iH',       [1:size(H,2)],...
				'iC',       [1:size(C,2)] + tmp(1),...
				'iB',       [1:size(B,2)] + tmp(2),...
				'iG',       [1:size(G,2)] + tmp(3),...
				'name',     {[Hnames; Cnames; Bnames; Gnames]},...
				'I',        I,...
				'sF',       {sF});


			%-Design description (an nx2 cellstr) - for saving and display
			%==========================================================================
			tmp = {sprintf('%d condition, +%d covariate, +%d block, +%d nuisance',...
				size(H,2),size(C,2),size(B,2),size(G,2));...
				sprintf('%d total, having %d degrees of freedom',...
				size(X,2),rank(X));...
				sprintf('leaving %d degrees of freedom from %d images',...
				size(X,1)-rank(X),size(X,1))};
			xsDes = struct('Design',    {DesName},...
				'Global_calculation',   {sGXcalc},...
				'Grand_mean_scaling',   {sGMsca},...
				'Global_normalisation', {sGloNorm},...
				'Parameters',           {tmp});

			fprintf('%30s\n','...done')                                             %-#


			%-Generate error covariance components (non-sphericity)
			%==========================================================================
			Vi          = spm_get_vc(I, factor);


			%-Assemble SPM structure
			%==========================================================================
			SPM.xY.P    = P;            % filenames
			SPM.xY.VY   = VY;           % mapped data
			SPM.nscan   = size(xX.X,1); % scan number
			SPM.xX      = xX;           % design structure
			SPM.xC      = xC;           % covariate structure
			SPM.xGX     = xGX;          % global structure
			SPM.xM      = xM;           % mask structure
			SPM.xsDes   = xsDes;        % description
			SPM.xVi.I   = I;            % factor matrix
			if numel(Vi) == 1
				SPM.xVi.V  = Vi{1};     % non-sphericity matrix
			else
				SPM.xVi.Vi = Vi;        % non-sphericity variance components
			end

			%-Automatic contrast generation for 'Full factorial'
			%--------------------------------------------------------------------------
			if strcmp(char(fieldnames(job.des)),'fd') && job.des.fd.contrasts
				SPM.factor = factor;
			end

			%-Save SPM.mat and set output argument
			%--------------------------------------------------------------------------
			fprintf('%-40s: ','Saving SPM configuration')                           %-#
			fmt = spm_get_defaults('mat.format');
			s = whos('SPM');
			if s.bytes > 2147483647, fmt = '-v7.3'; end
			save('SPM.mat', 'SPM', fmt);
			fprintf('%30s\n','...SPM.mat saved')                                    %-#

			out.spmmat{1} = fullfile(pwd, 'SPM.mat');

		end
	end

	methods (Access = protected)
		function dm = buildDesignMatrix (this)
			dm = buildDesignMatrix@ni.glm.Glm(this);
			dm = setupYscale(dm, 0, 1);
			dm.Yname = "Images";
		end
	end
end

function cfForm
	%-DesMtx argument components for covariate by factor interaction options
	% (Used for CFI's Covariate Centering (CC), GMscale & Global normalisation)
	%--------------------------------------------------------------------------
	CFIforms = {'[]',   'C',    '{}';...                        %-1
		'I(:,1)',       'FxC',  '{sF{1}}';...                   %-2
		'I(:,2)',       'FxC',  '{sF{2}}';...                   %-3
		'I(:,3)',       'FxC',  '{sF{3}}';...                   %-4
		'I(:,4)',       'FxC',  '{sF{4}}';...                   %-5
		'I(:,[4,2])',   'FxC',  '{sF{4},sF{2}}';...             %-6
		'I(:,[4,3])',   'FxC',  '{sF{4},sF{3}}' };              %-7

%-DesMtx I forms for covariate centering options
%--------------------------------------------------------------------------
CCforms = {'ones(nScan,1)',CFIforms{2:end,1},''}';

end