classdef RdmOptions < mixin.serializable & mixin.comparable
	properties
		distance(1,1)		string {mustBeMember(distance, ["euclidean", "correlation", "mahalanobis", "crossnobis"])} = "crossnobis"
		removeMean(1,1)		logical = false
	end
end