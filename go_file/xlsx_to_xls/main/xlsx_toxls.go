package main

import (
	"bufio"
	"fmt"
	"os"
	"path/filepath"
	"strings"
	"sync"

	"github.com/xuri/excelize/v2"
)

func main() {
	if len(os.Args) < 2 {
		fmt.Println("Usage: excel_to_tsv <file.xlsx>")
		return
	}

	inputFilePath := os.Args[1]
	f, err := excelize.OpenFile(inputFilePath)
	if err != nil {
		fmt.Println("Error opening xlsx file:", err)
		return
	}

	var wg sync.WaitGroup
	sheets := f.GetSheetList()
	for _, sheetName := range sheets {
		wg.Add(1)
		go func(sheetName string) {
			defer wg.Done()
			processSheet(f, sheetName, inputFilePath)
		}(sheetName)
	}
	wg.Wait()
}

func processSheet(f *excelize.File, sheetName, inputFilePath string) {
	outputFilePath := fmt.Sprintf("%s_%s.tsv", strings.TrimSuffix(inputFilePath, filepath.Ext(inputFilePath)), sheetName)
	outputFile, err := os.Create(outputFilePath)
	if err != nil {
		fmt.Println("Error creating tsv file:", err)
		return
	}
	defer outputFile.Close()

	writer := bufio.NewWriter(outputFile)
	rows, err := f.Rows(sheetName)
	if err != nil {
		fmt.Println("Error reading rows for sheet:", sheetName, err)
		return
	}

	for rows.Next() {
		columns, err := rows.Columns()
		if err != nil {
			fmt.Println("Error getting columns:", err)
			break
		}
		_, err = writer.WriteString(strings.Join(columns, "\t") + "\n")
		if err != nil {
			fmt.Println("Error writing to tsv file:", err)
			break
		}
	}
	writer.Flush()
	fmt.Printf("Successfully created %s\n", outputFilePath)
}
