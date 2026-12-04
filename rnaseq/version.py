"""One release identifier for the interface, exports and source packages."""
from collections.abc import MutableMapping
from typing import Any

VERSION='1.0.1'
EXPORT_REVISION='inner-radial-key-1.0.1'
VIEW_CACHE_KEYS=('computed_views','export_editor_preview','export_editor_styles',
                 'export_editor_styles_context','export_editor_applied','export_editor_zip')


def prepare_view_state(state: MutableMapping[str | int, Any]):
    """Refresh derived views after an update while retaining uploaded tables."""
    if state.get('_app_release')==VERSION:return
    for key in VIEW_CACHE_KEYS:state.pop(key,None)
    state['_app_release']=VERSION
