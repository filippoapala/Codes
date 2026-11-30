
# Dominick's Finer Foods: Soft Drink Sales Analysis Using PostgreSQL

## 1. Introduction

This project investigates the commercial performance of soft-drink products using the Dominick's Finer Foods dataset. The analysis is conducted using PostgreSQL, with the objective of extracting meaningful business insights from weekly retail sales data.

The project focuses on product-level and category-level performance, temporal sales patterns, profitability, and the relationship between special events and sales outcomes.

## 2. Database Architecture

The relational database consists of two principal tables:

- **soft_drink_sales:** Contains weekly sales observations, including sales revenue, quantities sold, prices, profitability, store information and special-event indicators.
- **soft_drink_products:** Contains product characteristics, including UPC identifiers, descriptions, categories, sizes and other product attributes.

The two tables are linked through the UPC (Universal Product Code), which acts as the primary key in the product table and as a foreign key in the sales table.

This relational structure allows commercial information to be combined with product characteristics, facilitating analysis at different levels of aggregation.



## 3. Analytical Objectives

The analysis is organized around five main research questions.

### 3.1 Product and Category Performance

The first objective is to identify the best-performing products and product categories.


- Average sales across product categories.
- Total quantities sold by category.
- Products generating the highest cumulative sales.
- Best-performing products within each category.

These calculations help identify the products and categories contributing most to overall commercial performance.

### 3.2 Temporal Analysis

The second objective is to investigate the evolution of sales and profitability over time.


- Months with the highest sales volumes.
- Periods generating the highest cumulative profitability.
- Potential seasonal patterns in consumer demand.

### 3.3 Special Events and Sales Performance

The third objective is to investigate differences in sales performance between observations associated with special events and those without special events.

The analysis compares cumulative sales and average weekly sales across the two groups.

This provides an initial descriptive assessment of whether special-event periods are associated with different sales outcomes.

### 3.4 Identification of High-Performing Products

The fourth objective is to identify the products generating the highest individual sales observations and cumulative sales.

The analysis distinguishes between:

- Products with the highest total sales across the sample.
- Products with the highest sales during special-event periods.
- The highest-performing product within each category.


## 4. Methodology

The analysis is performed directly in PostgreSQL through SQL queries organized into thematic sections.

The workflow consists of:

1. Retrieving and combining information from the relational tables.
2. Aggregating observations at product, category and temporal levels.
3. Applying conditional filters to isolate relevant subsets of observations.
4. Using ranking and window functions to identify high-performing products.
5. Comparing descriptive statistics across different commercial conditions.



## 5. Conclusion

This project demonstrates how SQL can be used not only to retrieve and manipulate relational data, but also to conduct structured exploratory data analysis.

By combining product characteristics with weekly sales observations, the analysis provides a framework for understanding product performance, category composition, temporal sales patterns and differences associated with special events.

The project also establishes a foundation for further quantitative analysis, including price elasticity estimation, promotion effectiveness and demand modelling.

