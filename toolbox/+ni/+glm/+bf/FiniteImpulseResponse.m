classdef FiniteImpulseResponse < ni.glm.bf.FourierSet
	methods (Access = protected)
		function this = setColumnNames (this)
			this.column = "Fir" + (1:this.order);
		end
		
		function bf = getBf (this, dt, ~)
			bin	= this.windowLength / this.order;
			bf	= kron(eye(this.order), ones(round(bin/dt),1));
		end
	end
end
