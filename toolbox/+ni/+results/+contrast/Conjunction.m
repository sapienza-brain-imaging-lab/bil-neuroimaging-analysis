classdef Conjunction < ni.glm.contrast.Conjunction & ni.results.contrast.BaseContrast
	methods (Access = ?ni.glm.contrast.BaseContrast)
		function this = Conjunction (contrast, conjunctionType, results, arg)
			arguments
				contrast(1,:)			ni.glm.contrast.Contrast
				conjunctionType(1,1)	ni.glm.contrast.ConjunctionType
				results(1,1)			ni.results.Results
				arg.name(1,1)			string = string(missing)
			end

			arg = namedargs2cell(arg);
			this = this@ni.glm.contrast.Conjunction(contrast, conjunctionType, arg{:});
			this = this@ni.results.contrast.BaseContrast(results);

			this.contrast = apply(this.contrast, this.results);
			if this.conjunctionType == ni.glm.contrast.ConjunctionType.Or
				this.contrast = orthogonalize(this.contrast);
			end
			this.df	= this.contrast(1).df;
			getContrastInfo(this);
		end
	end
	
	methods (Access = public)
		function fileName = save (this, fileName, arg)
			arguments
				this(1,:)				ni.results.contrast.BaseContrast
				fileName(1,:)			string = string(missing)
				arg.json(1,1)			logical = false
				arg.task(1,1)			string = string(missing)
				arg.thresholded(1,1)	logical = true
			end

			fileName = save@ni.results.contrast.BaseContrast(this, fileName, thresholded=arg.thresholded);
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
				that = applyToResults@ni.glm.contrast.Conjunction(this, results);
			end
		end
		
		function [none, stats] = evaluateContrast (this, betas, resMS)
			%-Compute conjunction as minimum of SPMs
			[~, stats] = evaluate(this.contrast, betas, resMS);
			stats = min(cat(1, stats), [], 1, 'includenan');
			none = NaN;
		end
	end
	
	methods (Access = protected)
		function dataset = getAmplitudeData (~)
			dataset = [];
		end

		function data = getStatsData (this)
			[~, data] = evaluate(this.contrast, this.results.beta, this.results.resMS);
			data = min(cat(1, data), [], 1, 'includenan');
		end
	end
end