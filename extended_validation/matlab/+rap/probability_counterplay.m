function out = probability_counterplay(nEstimate,totalEstimate,forecasts,caps,a2,settings)
%PROBABILITY_COUNTERPLAY Choose deviation using belief, then execute a response draw.
% One potential deviator commits first. A response means ALL others observe in
% time and play their profit-maximizing continuation. Caps are disclosed inputs.
arguments
 nEstimate (:,1) double
 totalEstimate (:,1) double
 forecasts (:,1) double
 caps (:,1) double
 a2 (1,1) double {mustBePositive,mustBeFinite}
 settings struct
end
base=rap.counterplay_stage(nEstimate,totalEstimate,forecasts,caps);
n=numel(forecasts);
assert(all(isfield(settings,{'operator','beliefProbability','actualProbability','uniformDraw'})), ...
 'rap:probabilityFields','Specify operator, beliefProbability, actualProbability, uniformDraw.');
i=settings.operator;
assert(isscalar(i)&&isfinite(i)&&i==fix(i)&&i>=1&&i<=n,'rap:eventOperator','Invalid potential deviator.');
p=settings.beliefProbability;actual=settings.actualProbability;draw=settings.uniformDraw;
assert(isscalar(p)&&isfinite(p)&&p>=0&&p<=1&&isscalar(actual)&&isfinite(actual)&&actual>=0&&actual<=1, ...
 'rap:probabilityRange','Probabilities must be in [0,1].');
assert(isscalar(draw)&&isfinite(draw)&&draw>=0&&draw<1,'rap:drawRange','Draw must be in [0,1).');
R=totalEstimate(i);otherCaps=caps;otherCaps(i)=[];outsideERS=sum(base.baselineQuantity)-base.baselineQuantity(i);
% Saturation breakpoints partition the continuation payoff into quadratics.
breaks=[0;caps(i);R];
for c=otherCaps'
 breaks(end+1,1)=R-c-sum(min(otherCaps,c)); %#ok<AGROW>
end
breaks=unique([0;caps(i);breaks(breaks>=0 & breaks<=caps(i))]);
candidates=breaks;
for k=1:numel(breaks)-1
 lo=breaks(k);hi=breaks(k+1);mid=(lo+hi)/2;
 if mid<R
  t=rap.level(R-mid,otherCaps',1);sat=otherCaps<t;free=sum(~sat);
  responseA=(R-sum(otherCaps(sat)))/(free+1);responseB=1/(free+1);
 else
  responseA=R;responseB=1;
 end
 A=(1-p)*(R-outsideERS)+p*responseA;B=(1-p)+p*responseB;
 candidates(end+1,1)=min(hi,max(lo,A/(2*B))); %#ok<AGROW>
end
baselinePart=2*a2*base.baselineQuantity(i)*(R-sum(base.baselineQuantity));
gain=zeros(size(candidates));noResponse=gain;response=gain;
for k=1:numel(candidates)
 b=candidates(k);
 if b>=R,t=0;else,t=rap.level(R-b,otherCaps',1);end
 noResponse(k)=2*a2*b*(R-outsideERS-b)-baselinePart;
 response(k)=2*a2*b*(R-b-sum(min(otherCaps,t)))-baselinePart;
 gain(k)=(1-p)*noResponse(k)+p*response(k);
end
[bestGain,k]=max(gain);bestBid=candidates(k);
% Equality retains ERS; avoid numerical toggling at an exact threshold.
deviates=bestGain>1e-9*max(1,abs(baselinePart));
responds=deviates && draw<actual;
if deviates
 event=struct('operator',i,'quantity',bestBid,'verified',true,'observedAt',1, ...
  'revisionDeadline',2,'responders',false(n,1));
 if responds,event.responders(:)=true;event.responders(i)=false;end
 out=rap.counterplay_stage(nEstimate,totalEstimate,forecasts,caps,event);
else
 out=base;
end
out.probabilityDecision=struct('operator',i,'beliefProbability',p,'actualProbability',actual, ...
 'uniformDraw',draw,'bestDeviationQuantity',bestBid,'bestDeviationExpectedGain',bestGain, ...
 'deviates',deviates,'responseOccurred',responds,'noResponseGain',noResponse(k), ...
 'responseGain',response(k),'actualExpectedGainIfDeviating',(1-actual)*noResponse(k)+actual*response(k));
if deviates
 out.probabilityDecision.realizedGain=2*a2*out.executedQuantity(i)*(R-sum(out.executedQuantity))-baselinePart;
else
 out.probabilityDecision.realizedGain=0;
end
end
