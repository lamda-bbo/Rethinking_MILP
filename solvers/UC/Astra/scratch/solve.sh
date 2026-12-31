#!/bin/bash
set -eu
exec /build/scuc "$1/model.mps" "$2"
