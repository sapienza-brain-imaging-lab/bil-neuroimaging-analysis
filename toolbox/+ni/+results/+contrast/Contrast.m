classdef Contrast < ni.glm.contrast.Contrast & ni.results.contrast.BaseContrast
	properties (GetAccess = public, SetAccess = private, Dependent)
		amplitude
		nullSpace
	end
	
	properties (GetAccess = ?ni.results.Results, SetAccess = private, Transient)
		xCon
	end
	
	properties (Access = private, Transient)
		trMV
		prNullSpace
		prAmplitude
		prStats
	end
	
	methods (Access = ?ni.glm.contrast.BaseContrast)
		function this = Contrast (contrast, results)
			arguments
				contrast(1,1)	ni.glm.contrast.Contrast
				results(1,1)	ni.results.Results
			end
			
			this = this@ni.glm.contrast.Contrast(contrast.name, contrast.type, contrast.predictor, contrast.weight);
			this = this@ni.results.contrast.BaseContrast(results);

			this = computeCoefficients(this, this.results.designMatrix);
			if ~isempty(this)
				setContrast(this, spm_FcUtil('set', char(this.name), char(this.type), 'c', this.coefficient', this.results.xX.xKXs));
				getContrastInfo(this);
			end
		end
	end
	
	methods
		function amplitude = get.amplitude (this)
			amplitude = this.cinfo.getAmplitude();
		end
		
		function nullSpace = get.nullSpace (this)
			if this.type == ni.glm.contrast.ContrastType.F
				sX = this.results.xX.xKXs;
				nullSpace = spm_FcUtil('Y0', this.xCon, sX, eye(spm_sp('size',sX,2)));
			else
				nullSpace = [];
			end
		end

		function o = orthogonal (this)
			if isempty(this)
				o = logical.empty;
			elseif isscalar(this)
				o = true;
			else
				for i=find([this.results] ~= this(1).results)
					this(i) = ni.results.contrast.Contrast(this(i), this(1).results);
				end
				o = spm_FcUtil('|_?', [this.xCon], this(1).results.xX.xKXs);
			end
		end
		
		function this = orthogonalize (this)
			if numel(this) < 2
				return;
			end
			for i=find([this.results] ~= this(1).results)
				this(i) = ni.results.contrast.Contrast(this(i), this(1).results);
			end
			
			sX = this(1).results.xX.xKXs;
			if ~spm_FcUtil('|_?', [this.xCon], sX)
				%-Successively orthogonalise
				i = 2;
				while i <= numel(this)
					%-Orthogonalise (subspace spanned by) contrast i w.r.t. previous
					oxCon = spm_FcUtil('|_', this(i).xCon, sX, [this(1:i-1).xCon]);
					
					%-See if this orthogonalised contrast has already been entered
					% or is colinear with a previous one. Define a new contrast if
					% neither is the case.
					if spm_FcUtil('0|[]', oxCon, sX)	%-Contrast was colinear with a previous one - drop it
						this(i) = [];
					else	%-Define orthogonalised contrast as new contrast
						% Contrasts are handles: do not modify the original one
						this(i) = ni.results.contrast.Contrast(ni.glm.contrast.Contrast(this(i).name, this(i).type, this(i).predictor, this(i).weight), this(i).results);
						setContrast(this(i), oxCon);
						i = i + 1;
					end
				end
			end
		end
		
		function fileName = save (this, fileName, what, arg)
			arguments
				this(1,1)				ni.results.contrast.Contrast
				fileName(1,1)			string = string(missing)
				what(1,1)				string {mustBeMember(what, ["amplitude", "stats"])} = "stats"
				arg.json(1,1)			logical = false
				arg.task(1,1)			string = string(missing)
				arg.thresholded(1,1)	logical = true
			end

			if what == "stats"
				fileName = save@ni.results.contrast.BaseContrast(this, fileName, thresholded=arg.thresholded);
			else
				fileName = getFileName(this, fileName, "amplitude");
				save(this.amplitude, fileName);
			end
			if arg.json
				saveSidecar(this, fileName, task=arg.task);
			end
		end
	end

	methods (Access = protected)
		function that = applyToResults (this, results)
			if this.results == results
				that = this;
			else
				that = applyToResults@ni.glm.contrast.Contrast(this, results);
			end
		end
		
		function that = createConjunction (this, conjunctionType, name)
			that = ni.results.contrast.Conjunction(this, conjunctionType, this(1).results, 'name', name);
		end
		
		function [Vcon, Vspm] = evaluateContrast (this, betas, resMS)
			switch this.type
				case ni.glm.contrast.ContrastType.T
					%-Implement contrast as sum of scaled beta images
					Vspm = Inf;
					Vcon = this.xCon.c' * betas;
					Vc   = this.xCon.c' * this.results.xX.Bcov * this.xCon.c;
					Vspm = min(Vspm, Vcon ./ sqrt(resMS*Vc));
				case ni.glm.contrast.ContrastType.F
					%-Implement ESS as sum of squared weighted beta images
					Vspm = Inf;
					R    = spm_FcUtil('Hsqr', this.xCon, this.results.xX.xKXs);	%-Residual (in parameter space) forming mtx
					e    = R * betas;			%-residuals as DataMtx
					Vcon = sum(e.^2, 1);		%-ResSS
					Vspm = min(Vspm, Vcon ./ this.trMV ./ resMS);
			end
		end
	end
	
	methods (Access = private)
		function setContrast (this, xCon)
			X1o					= spm_FcUtil('X1o', xCon, this.results.xX.xKXs);
			[this.trMV, trMVMV]	= spm_SpUtil('trMV', X1o, this.results.xX.V);
			xCon.eidf			= this.trMV^2 / trMVMV;
			this.df				= [xCon.eidf, this.results.xX.erdf];
			this.coefficient	= xCon.c';
			this.xCon			= xCon;
		end
	end
	
	methods (Access = protected)
		function dataset = getAmplitudeData (this)
			computeContrast(this);
			dataset = this.prAmplitude;
		end

		function data = getStatsData (this)
			computeContrast(this);
			data = this.prStats;
		end
	end
	
	methods (Access = private)
		function computeContrast (this)
			if isempty(this.prAmplitude)
				[this.prAmplitude, this.prStats] = evaluateContrast(this, this.results.beta, this.results.resMS);
				this.prAmplitude = ni.dataset.Dataset(ni.types.dimensions.Maps(this.name + "_amplitude"), this.results.space, this.prAmplitude, true);
			end
		end
	end
end
