// Show the actual saved Stage 2 picture, with the S calculation separate.
(() => {
  const panel = __PANEL_JSON__;
  const params = new URLSearchParams(location.search);
  const destination = '../synteny/report.html';
  function address() {
    const url = new URL(destination, location.href);
    const model = params.get('model') || params.get('legacy_model');
    const region = document.querySelector('[data-control="region"],#region')?.value;
    if(model) url.searchParams.set('model',model);
    else if(region) url.searchParams.set('region',region);
    return url.href;
  }
  window.addEventListener('hashchange', () => {
    if (location.hash === '#syntenyReview') location.replace(address());
  });
  if (['synteny','preliminary-synteny'].includes(params.get('view')) || location.hash === '#syntenyReview') {
    location.replace(address());
    return;
  }
  function mount() {
    const main = document.querySelector('main');
    if (!main || document.getElementById('stage2SyntenyLink')) return;
    const nav = document.createElement('nav');
    nav.setAttribute('aria-label', 'Saved Stage 2 synteny');
    const link = document.createElement('a');
    link.id = 'stage2SyntenyLink'; link.href = destination;
    link.textContent = 'Synteny · Stage 2';
    link.addEventListener('click',event=>{event.preventDefault();location.href=address();});
    nav.append(link); main.prepend(nav);
    const style = document.createElement('style');
    style.textContent = '#openSyntenyStop,#syntenyReview{display:none!important}';
    document.head.append(style);
  }
  mount();
  // Historical reports materialize the review step after their scripts load.
  const observer = new MutationObserver(() => {
    mount();
    if(document.getElementById('stage2SyntenyLink')) observer.disconnect();
  });
  observer.observe(document.documentElement, {childList:true, subtree:true});
  if(document.getElementById('stage2SyntenyLink')) observer.disconnect();
})();
