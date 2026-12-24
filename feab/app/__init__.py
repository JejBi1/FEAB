from feab.app.session import CommandError, Session
from feab.app import results_api  # registers the result commands
from feab.app import calculix_io, catalog, checks, combine, edit, environment, meshes, evaluate, preview, refine, results_file, runctl, study, verification  # register their commands
from feab.app import extensions

extensions.load()                  # the commands of the upper packages (`report`); last, they import `feab.app.session`
