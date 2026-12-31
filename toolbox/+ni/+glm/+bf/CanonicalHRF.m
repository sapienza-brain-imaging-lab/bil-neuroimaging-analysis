classdef CanonicalHRF < ni.glm.bf.BasisFunction
	properties (Access = public, Dependent, AbortSet)
		timeDerivative(1,1)			logical
		dispersionDerivative(1,1)	logical
	end
	
	properties (Access = private)
		td = false
		dd = false
	end

	methods
		function this = CanonicalHRF (td, dd)
			if nargin
				this.timeDerivative = td;
			end
			if nargin > 1
				this.dispersionDerivative = dd;
			end
			this = setColumnNames(this);
		end
		
		function td = get.timeDerivative (this)
			td = this.td;
		end
		
		function dd = get.dispersionDerivative (this)
			dd = this.dd;
		end
		
		function this = set.timeDerivative (this, td)
			this.td = td;
			if td
				this.numColumns = 2 + double(this.dd);
			else
				this.dd = false;
				this.numColumns = 1;
			end
			this = setColumnNames(this);
		end
		
		function this = set.dispersionDerivative (this, dd)
			this.dd = dd;
			if dd
				this.td = true;
				this.numColumns = 3;
			else
				this.numColumns = 1 + double(this.td);
			end
			this = setColumnNames(this);
		end
	end
	
	methods (Access = protected)
		function bf = getBf (this, dt, resolution)
			[bf, p] = spm_hrf(dt, [], resolution);
			if this.timeDerivative			%-Add time derivative
				dp   = 1;
				p(6) = p(6) + dp;
				D    = (bf(:,1) - spm_hrf(dt, p, resolution))/dp;
				bf   = [bf D(:)];
				p(6) = p(6) - dp;
			end
			if this.dispersionDerivative	%-Add dispersion derivative
				dp   = 0.01;
				p(3) = p(3) + dp;
				D    = (bf(:,1) - spm_hrf(dt, p, resolution))/dp;
				bf   = [bf D(:)];
			end
		end
	end
	
	methods (Access = private)
		function this = setColumnNames (this)
			if this.dd
				this.column = ["Hrf", "TimeDerivative", "DispersionDerivative"];
			elseif this.td
				this.column = ["Hrf", "TimeDerivative"];
			else
				this.column = "Hrf";
			end
		end
	end
end
