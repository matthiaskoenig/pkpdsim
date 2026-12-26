"use strict";
const drawing = document.querySelector('.atlas-map svg');
const zoom = document.getElementById('zoom');
const narrow = matchMedia('(max-width:1080px)');
if (drawing && drawing.dataset.portraitBox) {
  const box = drawing.getAttribute('viewBox');
  const panels = Array.from(drawing.querySelectorAll('[data-portrait-transform]'), group => ({
    group, transform:group.getAttribute('transform')
  }));
  function arrange() {
    const portrait = narrow.matches && !document.body.classList.contains('fit');
    const view = portrait ? drawing.dataset.portraitBox : box;
    drawing.setAttribute('viewBox',view);
    const [, , width, height] = view.split(' ');
    drawing.setAttribute('width',width);
    drawing.setAttribute('height',height);
    drawing.classList.toggle('portrait',portrait);
    for(const {group,transform} of panels) {
      group.setAttribute('transform',portrait ? group.dataset.portraitTransform : transform);
    }
    zoom.textContent=portrait?'Fit':'Stack';
  }
  narrow.addEventListener('change',arrange);
  zoom.addEventListener('click',()=>{
    zoom.setAttribute('aria-pressed',String(document.body.classList.toggle('fit')));
    arrange();
    drawing.scrollIntoView({block:'start'});
  });
  arrange();
} else {
  zoom.remove();
  document.body.classList.add('fit');
}
