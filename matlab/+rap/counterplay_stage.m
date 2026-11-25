function out = counterplay_stage(nEstimate, totalEstimate, forecasts, caps, event)
%COUNTERPLAY_STAGE Predictions from consensus followed by an observed-bid response.
% Caps are explicitly disclosed inputs, not recovered private forecasts.
% An event represents an authenticated market/announcement feed in simulation.
% No event means no response. Predicted intentions never activate a backup.
arguments
 nEstimate (:,1) double {mustBeFinite,mustBePositive}
 totalEstimate (:,1) double {mustBeFinite,mustBePositive}
 forecasts (:,1) double {mustBeFinite,mustBePositive}
 caps (:,1) double {mustBeFinite,mustBeNonnegative}
 event struct = struct()
end
n=numel(forecasts);tol=1e-7;
assert(n>=2 && numel(nEstimate)==n && numel(totalEstimate)==n && numel(caps)==n,'rap:dimensions','Input dimensions disagree.');
assert(max(abs(nEstimate-n))<tol && max(totalEstimate)-min(totalEstimate)<tol*max(totalEstimate), ...
 'rap:consensusNotReady','Consensus estimates are not sufficiently consistent.');
baseline=totalEstimate./(2*nEstimate);
assert(all(baseline<=caps+tol),'rap:baselineInfeasible','Uncapped ERS is infeasible; use a constrained controller before counterplay.');
% Round only numerical consensus noise at a binding cap.
baseline=min(baseline,caps);
prediction=zeros(n);backup=nan(n);
for i=1:n
 prediction(i,:)=min(caps',totalEstimate(i)*(n+1)/(4*n));
 backup(i,:)=min(caps(i),max(0,(totalEstimate(i)-prediction(i,:)-(n-2)*baseline(i))/2));
 backup(i,i)=NaN;
end
out=struct('baselineQuantity',baseline,'predictedQuantityRowsObservers',prediction, ...
 'backupRowsRespondersColumnsDeviators',backup,'executedQuantity',baseline, ...
 'executedAlpha',baseline./forecasts,'responders',false(n,1),'status','adherence', ...
 'followerBestResponseResidual',NaN);
if isempty(fieldnames(event)),return;end
required={'operator','quantity','verified','observedAt','revisionDeadline','responders'};
assert(all(isfield(event,required)),'rap:eventFields','Incomplete observation event.');
i=event.operator;
assert(isscalar(i)&&isfinite(i)&&i==fix(i)&&i>=1&&i<=n,'rap:eventOperator','Invalid operator.');
assert(isscalar(event.quantity)&&isfinite(event.quantity)&&event.quantity>=0&&event.quantity<=caps(i), ...
 'rap:eventQuantity','Committed bid violates its disclosed cap.');
assert(islogical(event.verified)&&isscalar(event.verified),'rap:eventVerified','verified must be logical.');
assert(islogical(event.responders)&&numel(event.responders)==n,'rap:responders','responders must be an n-element logical mask.');
assert(~event.responders(i),'rap:lockedBid','The committed deviator cannot respond to itself.');
assert(isscalar(event.observedAt)&&isscalar(event.revisionDeadline)&&isfinite(event.observedAt)&&isfinite(event.revisionDeadline), ...
 'rap:eventTime','Observation times must be finite scalars.');
if ~event.verified,out.status='unverified_no_action';return;end
out.executedQuantity(i)=event.quantity;
if abs(event.quantity-baseline(i))<=tol
 out.status='observed_adherence';
elseif event.observedAt>=event.revisionDeadline
 out.status='deadline_closed';
elseif ~any(event.responders)
 out.status='no_responders';
else
 mask=event.responders(:);out.responders=mask;
 % Shared verified bids and disclosed caps define a conditional follower game.
 % Each responder computes the level using its own aggregate estimate.
 outside=sum(out.executedQuantity(~mask));
 for j=find(mask)'
  residual=totalEstimate(j)-outside;
  if residual<=0,t=0;else,t=rap.level(residual,caps(mask)',1);end
  out.executedQuantity(j)=min(caps(j),t);
 end
 br=min(caps(mask),max(0,(totalEstimate(mask)-sum(out.executedQuantity)+out.executedQuantity(mask))/2));
 out.followerBestResponseResidual=max(abs(br-out.executedQuantity(mask)));
 out.status='counterplay_executed';
end
out.executedAlpha=out.executedQuantity./forecasts;
end
