// Clipboard access is optional. Code stays selectable in every browser.
if (navigator.clipboard && window.isSecureContext) {
  document.querySelectorAll('.code-block').forEach((block) => {
    const button = block.querySelector('.copy');
    button.hidden = false;
    button.addEventListener('click', async () => {
      try {
        await navigator.clipboard.writeText(block.querySelector('code').textContent);
        button.textContent = 'Copied';
      } catch {
        button.textContent = 'Select code';
      }
      setTimeout(() => { button.textContent = 'Copy'; }, 1800);
    });
  });
}
