// Saved exports link to the scored evidence; live Stage 2 review is unchanged.
(() => {
  const panel = __PANEL_JSON__;
  const params = new URLSearchParams(location.search);
  const preliminary = params.get('view') === 'preliminary-synteny';
  const destination = '../../score/report.html#synteny/' + encodeURIComponent(panel);
  window.addEventListener('hashchange', () => {
    if (!preliminary && location.hash === '#syntenyReview') location.replace(destination);
  });
  if (params.get('view') === 'synteny' || location.hash === '#syntenyReview') {
    location.replace(destination + (params.get('model') ? '/' + encodeURIComponent(params.get('model')) : ''));
    return;
  }
  function mount() {
    const main = document.querySelector('main');
    if (!main || document.getElementById('calculatedSyntenyLink')) return;
    const nav = document.createElement('nav');
    nav.setAttribute('aria-label', 'Saved synteny evidence');
    const link = document.createElement('a');
    link.id = 'calculatedSyntenyLink'; link.href = destination;
    link.textContent = 'Calculated synteny · score and matched neighbors';
    nav.append(link);
    const prior = document.createElement('a');
    prior.href = 'report.html?view=preliminary-synteny';
    prior.textContent = 'Preliminary neighborhood · saved Stage 2';
    prior.style.marginLeft = '20px'; nav.append(prior); main.prepend(nav);
    const style = document.createElement('style');
    style.textContent = '#openSyntenyStop{display:none!important}' +
      (preliminary ? '' : '#syntenyReview{display:none!important}');
    document.head.append(style);
  }
  mount();
  // Historical reports materialize the review step after their scripts load.
  const observer = new MutationObserver(() => {
    mount();
    const review = document.getElementById('syntenyReview');
    if (!review) return;
    review.querySelector('summary').textContent = 'Preliminary neighborhood · saved Stage 2';
    if (preliminary) review.open = true;
    observer.disconnect();
  });
  observer.observe(document.documentElement, {childList:true, subtree:true});
  const review = document.getElementById('syntenyReview');
  if (review) {
    review.querySelector('summary').textContent = 'Preliminary neighborhood · saved Stage 2';
    if (preliminary) review.open = true;
    observer.disconnect();
  }
})();
