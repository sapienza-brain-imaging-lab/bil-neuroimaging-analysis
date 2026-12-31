classdef FourierSet < ni.glm.bf.BasisFunction
	properties (Access = public)
		windowLength(1,1)			double {mustBePositive} = 24
	end
	
	properties (Access = public, Dependent, AbortSet)
		order(1,1)					double {mustBeInteger, mustBePositive}
	end
	
	properties (Access = private)
		prOrder = 4
	end

	methods
		function this = FourierSet (wl, o)
			if nargin
				this.windowLength = wl;
			end
			if nargin > 1
				this.prOrder = o;
			end
			this = configure(this);
		end
		
		function order = get.order (this)
			order = this.prOrder;
		end
		
		function this = set.order (this, order)
			this.prOrder = order;
			this = configure(this);
		end
	end

	methods (Access = private)
		function this = configure (this)
			this = setColumnNames(this);
			this.numColumns = length(this.column);
		end
	end
	
	methods (Access = protected)
		function this = setColumnNames (this)
			this.column = ["FourierConstant", reshape(["FourierSine"; "FourierCosine"] + (1:this.order), 1, [])];
		end
		
		function bf = getBf (this, dt, ~)
			pst			= (0:dt:this.windowLength)';
			pst			= pst/max(pst);
			g			= ones(size(pst));
			bf			= [g, zeros(size(pst,1), this.order*2)];
			for i = 1:this.order
				bf(:,[i*2,i*2+1]) = [g.*sin(i*2*pi*pst), g.*cos(i*2*pi*pst)];
			end
		end
	end
end
