#!/bin/bash
# Quick syntax validation for Nextflow pipelines

echo "Testing Production Pipeline Syntax..."
echo "======================================"

nextflow run workflows/production.nf --help

if [ $? -eq 0 ]; then
    echo "[+] Production pipeline syntax OK"
else
    echo "[-] Production pipeline has syntax errors"
    exit 1
fi

echo ""
echo "Testing Analysis Pipeline Syntax..."
echo "======================================"

nextflow run workflows/analysis.nf --help

if [ $? -eq 0 ]; then
    echo "[+] Analysis pipeline syntax OK"
else
    echo "[-] Analysis pipeline has syntax errors"
    exit 1
fi

echo ""
echo "All syntax checks passed!"
