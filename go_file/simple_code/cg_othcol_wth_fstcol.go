package main

import (
	"encoding/csv"
	"flag"
	"fmt"
	"os"
)

func main() {
	inputFile1 := flag.String("i", "", "Path to the first input file")
	columnFile := flag.String("c", "", "Path to the second input file with columns to replace")
	outputFile := flag.String("o", "demo.txt", "Output file path (default is demo.txt)")

	flag.Parse()

	if *inputFile1 == "" || *columnFile == "" {
		fmt.Println("You can use this tool when you have some data in the same format and name as the original file that needs to be replaced")
		flag.PrintDefaults()
		return
	}

	file2, err := os.Open(*columnFile)
	if err != nil {
		fmt.Println("Error opening column file:", err)
		return
	}
	defer file2.Close()

	csvReader2 := csv.NewReader(file2)
	csvReader2.Comma = '\t'
	records2, err := csvReader2.ReadAll()
	if err != nil {
		fmt.Println("Error reading column file:", err)
		return
	}

	replacementMap := make(map[string][]string)
	for _, record := range records2 {
		// fmt.Println(record[1:])
		replacementMap[record[0]] = record[1:]
	}
	// fmt.Println(replacementMap)

	file1, err := os.Open(*inputFile1)
	if err != nil {
		fmt.Println("Error opening input file:", err)
		return
	}
	defer file1.Close()

	csvReader1 := csv.NewReader(file1)
	csvReader1.Comma = '\t'
	records1, err := csvReader1.ReadAll()
	if err != nil {
		fmt.Println("Error reading input file:", err)
		return
	}

	for _, record := range records1 {
		if newValues, ok := replacementMap[record[0]]; ok {
			fmt.Println("Replacing values for:", record[0])
			fmt.Println("Old values:", record[1:])
			fmt.Println("New values:", newValues)
			record[1] = newValues[0]
			if len(newValues) > 1 {
				copy(record[2:], newValues[1:])
			}
		}
	}

	newFile, err := os.Create(*outputFile)
	if err != nil {
		fmt.Println("Error creating output file:", err)
		return
	}
	defer newFile.Close()

	csvWriter := csv.NewWriter(newFile)
	csvWriter.Comma = '\t'
	err = csvWriter.WriteAll(records1)
	if err != nil {
		fmt.Println("Error writing to output file:", err)
		return
	}

	fmt.Println("File has been updated successfully. Output file:", *outputFile)
}
