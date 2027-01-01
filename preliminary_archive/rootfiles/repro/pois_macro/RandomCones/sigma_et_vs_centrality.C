#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_et_vs_centrality()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:30:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,800);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16.06,-1.14375,85.14,6.48125);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.05);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_area_basic_fx1042[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_area_basic_fy1042[9] = { 5.795156, 5.462688, 4.887656, 4.056227, 3.289817, 2.563622, 1.998044, 1.56113, 1.278485 };
   Double_t g_area_basic_fex1042[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_area_basic_fey1042[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   TGraphErrors *gre = new TGraphErrors(9,g_area_basic_fx1042,g_area_basic_fy1042,g_area_basic_fex1042,g_area_basic_fey1042);
   gre->SetName("g_area_basic");
   gre->SetTitle("Graph");

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#ff0000");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_area_basic1042 = new TH1F("Graph_g_area_basic1042","Graph",100,0,88);
   Graph_g_area_basic1042->SetMinimum(0);
   Graph_g_area_basic1042->SetMaximum(6.1);
   Graph_g_area_basic1042->SetDirectory(nullptr);
   Graph_g_area_basic1042->SetStats(0);
   Graph_g_area_basic1042->SetLineWidth(2);
   Graph_g_area_basic1042->SetMarkerStyle(20);
   Graph_g_area_basic1042->SetMarkerSize(1.2);
   Graph_g_area_basic1042->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_area_basic1042->GetXaxis()->SetRange(0,91);
   Graph_g_area_basic1042->GetXaxis()->SetLabelFont(42);
   Graph_g_area_basic1042->GetXaxis()->SetLabelSize(0.05);
   Graph_g_area_basic1042->GetXaxis()->SetTitleSize(0.05);
   Graph_g_area_basic1042->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_area_basic1042->GetXaxis()->SetTitleFont(42);
   Graph_g_area_basic1042->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_area_basic1042->GetYaxis()->SetLabelFont(42);
   Graph_g_area_basic1042->GetYaxis()->SetLabelSize(0.05);
   Graph_g_area_basic1042->GetYaxis()->SetTitleSize(0.05);
   Graph_g_area_basic1042->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_area_basic1042->GetYaxis()->SetTitleFont(42);
   Graph_g_area_basic1042->GetZaxis()->SetLabelFont(42);
   Graph_g_area_basic1042->GetZaxis()->SetLabelSize(0.05);
   Graph_g_area_basic1042->GetZaxis()->SetTitleSize(0.05);
   Graph_g_area_basic1042->GetZaxis()->SetTitleOffset(1);
   Graph_g_area_basic1042->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_area_basic1042);
   
   gre->Draw("ap");
   
   Double_t Area_fx1043[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Area_fy1043[9] = { 4.765806, 4.31279, 3.662549, 2.973468, 2.431756, 1.975516, 1.603617, 1.326635, 1.153884 };
   Double_t Area_fex1043[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Area_fey1043[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Area_fx1043,Area_fy1043,Area_fex1043,Area_fey1043);
   gre->SetName("Area");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#ff0000");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#ff0000");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(24);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_Area1043 = new TH1F("Graph_Area1043","Graph",100,0,88);
   Graph_Area1043->SetMinimum(0.7926918);
   Graph_Area1043->SetMaximum(5.126998);
   Graph_Area1043->SetDirectory(nullptr);
   Graph_Area1043->SetStats(0);
   Graph_Area1043->SetLineWidth(2);
   Graph_Area1043->SetMarkerStyle(20);
   Graph_Area1043->SetMarkerSize(1.2);
   Graph_Area1043->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Area1043->GetXaxis()->SetLabelFont(42);
   Graph_Area1043->GetXaxis()->SetLabelSize(0.05);
   Graph_Area1043->GetXaxis()->SetTitleSize(0.05);
   Graph_Area1043->GetXaxis()->SetTitleOffset(1.4);
   Graph_Area1043->GetXaxis()->SetTitleFont(42);
   Graph_Area1043->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_Area1043->GetYaxis()->SetLabelFont(42);
   Graph_Area1043->GetYaxis()->SetLabelSize(0.05);
   Graph_Area1043->GetYaxis()->SetTitleSize(0.05);
   Graph_Area1043->GetYaxis()->SetTitleOffset(1.4);
   Graph_Area1043->GetYaxis()->SetTitleFont(42);
   Graph_Area1043->GetZaxis()->SetLabelFont(42);
   Graph_Area1043->GetZaxis()->SetLabelSize(0.05);
   Graph_Area1043->GetZaxis()->SetTitleSize(0.05);
   Graph_Area1043->GetZaxis()->SetTitleOffset(1);
   Graph_Area1043->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Area1043);
   
   gre->Draw("p");
   
   Double_t g_mult_basic_fx1044[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_mult_basic_fy1044[9] = { 5.75128, 5.433805, 4.853599, 4.041672, 3.277644, 2.556041, 1.996717, 1.571788, 1.292638 };
   Double_t g_mult_basic_fex1044[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_mult_basic_fey1044[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_mult_basic_fx1044,g_mult_basic_fy1044,g_mult_basic_fex1044,g_mult_basic_fey1044);
   gre->SetName("g_mult_basic");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#3366ff");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#3366ff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(21);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_mult_basic1044 = new TH1F("Graph_g_mult_basic1044","Graph",100,0,88);
   Graph_g_mult_basic1044->SetMinimum(0);
   Graph_g_mult_basic1044->SetMaximum(6.1);
   Graph_g_mult_basic1044->SetDirectory(nullptr);
   Graph_g_mult_basic1044->SetStats(0);
   Graph_g_mult_basic1044->SetLineWidth(2);
   Graph_g_mult_basic1044->SetMarkerStyle(20);
   Graph_g_mult_basic1044->SetMarkerSize(1.2);
   Graph_g_mult_basic1044->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_mult_basic1044->GetXaxis()->SetRange(0,91);
   Graph_g_mult_basic1044->GetXaxis()->SetLabelFont(42);
   Graph_g_mult_basic1044->GetXaxis()->SetLabelSize(0.05);
   Graph_g_mult_basic1044->GetXaxis()->SetTitleSize(0.05);
   Graph_g_mult_basic1044->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_mult_basic1044->GetXaxis()->SetTitleFont(42);
   Graph_g_mult_basic1044->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_mult_basic1044->GetYaxis()->SetLabelFont(42);
   Graph_g_mult_basic1044->GetYaxis()->SetLabelSize(0.05);
   Graph_g_mult_basic1044->GetYaxis()->SetTitleSize(0.05);
   Graph_g_mult_basic1044->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_mult_basic1044->GetYaxis()->SetTitleFont(42);
   Graph_g_mult_basic1044->GetZaxis()->SetLabelFont(42);
   Graph_g_mult_basic1044->GetZaxis()->SetLabelSize(0.05);
   Graph_g_mult_basic1044->GetZaxis()->SetTitleSize(0.05);
   Graph_g_mult_basic1044->GetZaxis()->SetTitleOffset(1);
   Graph_g_mult_basic1044->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_mult_basic1044);
   
   gre->Draw("p");
   
   Double_t Multiplicity_fx1045[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Multiplicity_fy1045[9] = { 4.958985, 4.477394, 3.765888, 3.028489, 2.457896, 1.987096, 1.608379, 1.332689, 1.170347 };
   Double_t Multiplicity_fex1045[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Multiplicity_fey1045[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Multiplicity_fx1045,Multiplicity_fy1045,Multiplicity_fex1045,Multiplicity_fey1045);
   gre->SetName("Multiplicity");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#3366ff");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#3366ff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(25);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_Multiplicity1045 = new TH1F("Graph_Multiplicity1045","Graph",100,0,88);
   Graph_Multiplicity1045->SetMinimum(0.7914829);
   Graph_Multiplicity1045->SetMaximum(5.337849);
   Graph_Multiplicity1045->SetDirectory(nullptr);
   Graph_Multiplicity1045->SetStats(0);
   Graph_Multiplicity1045->SetLineWidth(2);
   Graph_Multiplicity1045->SetMarkerStyle(20);
   Graph_Multiplicity1045->SetMarkerSize(1.2);
   Graph_Multiplicity1045->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Multiplicity1045->GetXaxis()->SetLabelFont(42);
   Graph_Multiplicity1045->GetXaxis()->SetLabelSize(0.05);
   Graph_Multiplicity1045->GetXaxis()->SetTitleSize(0.05);
   Graph_Multiplicity1045->GetXaxis()->SetTitleOffset(1.4);
   Graph_Multiplicity1045->GetXaxis()->SetTitleFont(42);
   Graph_Multiplicity1045->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_Multiplicity1045->GetYaxis()->SetLabelFont(42);
   Graph_Multiplicity1045->GetYaxis()->SetLabelSize(0.05);
   Graph_Multiplicity1045->GetYaxis()->SetTitleSize(0.05);
   Graph_Multiplicity1045->GetYaxis()->SetTitleOffset(1.4);
   Graph_Multiplicity1045->GetYaxis()->SetTitleFont(42);
   Graph_Multiplicity1045->GetZaxis()->SetLabelFont(42);
   Graph_Multiplicity1045->GetZaxis()->SetLabelSize(0.05);
   Graph_Multiplicity1045->GetZaxis()->SetTitleSize(0.05);
   Graph_Multiplicity1045->GetZaxis()->SetTitleOffset(1);
   Graph_Multiplicity1045->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Multiplicity1045);
   
   gre->Draw("p");
   
   Double_t g_sub1_basic_fx1046[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_sub1_basic_fy1046[9] = { 5.511471, 5.186913, 4.632563, 3.866348, 3.09838, 2.432583, 1.892421, 1.469041, 1.187671 };
   Double_t g_sub1_basic_fex1046[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sub1_basic_fey1046[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_sub1_basic_fx1046,g_sub1_basic_fy1046,g_sub1_basic_fex1046,g_sub1_basic_fey1046);
   gre->SetName("g_sub1_basic");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#009900");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#009900");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(22);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_sub1_basic1046 = new TH1F("Graph_g_sub1_basic1046","Graph",100,0,88);
   Graph_g_sub1_basic1046->SetMinimum(0);
   Graph_g_sub1_basic1046->SetMaximum(6.1);
   Graph_g_sub1_basic1046->SetDirectory(nullptr);
   Graph_g_sub1_basic1046->SetStats(0);
   Graph_g_sub1_basic1046->SetLineWidth(2);
   Graph_g_sub1_basic1046->SetMarkerStyle(20);
   Graph_g_sub1_basic1046->SetMarkerSize(1.2);
   Graph_g_sub1_basic1046->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_sub1_basic1046->GetXaxis()->SetRange(0,91);
   Graph_g_sub1_basic1046->GetXaxis()->SetLabelFont(42);
   Graph_g_sub1_basic1046->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sub1_basic1046->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sub1_basic1046->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sub1_basic1046->GetXaxis()->SetTitleFont(42);
   Graph_g_sub1_basic1046->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_sub1_basic1046->GetYaxis()->SetLabelFont(42);
   Graph_g_sub1_basic1046->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sub1_basic1046->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sub1_basic1046->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sub1_basic1046->GetYaxis()->SetTitleFont(42);
   Graph_g_sub1_basic1046->GetZaxis()->SetLabelFont(42);
   Graph_g_sub1_basic1046->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sub1_basic1046->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sub1_basic1046->GetZaxis()->SetTitleOffset(1);
   Graph_g_sub1_basic1046->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sub1_basic1046);
   
   gre->Draw("p");
   
   Double_t Iterative_fx1047[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t Iterative_fy1047[9] = { 4.760086, 4.343077, 3.782544, 3.114327, 2.567826, 2.080083, 1.674147, 1.346345, 1.117035 };
   Double_t Iterative_fex1047[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Iterative_fey1047[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,Iterative_fx1047,Iterative_fy1047,Iterative_fex1047,Iterative_fey1047);
   gre->SetName("Iterative");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#009900");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#009900");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(26);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_Iterative1047 = new TH1F("Graph_Iterative1047","Graph",100,0,88);
   Graph_Iterative1047->SetMinimum(0.7527301);
   Graph_Iterative1047->SetMaximum(5.124391);
   Graph_Iterative1047->SetDirectory(nullptr);
   Graph_Iterative1047->SetStats(0);
   Graph_Iterative1047->SetLineWidth(2);
   Graph_Iterative1047->SetMarkerStyle(20);
   Graph_Iterative1047->SetMarkerSize(1.2);
   Graph_Iterative1047->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Iterative1047->GetXaxis()->SetLabelFont(42);
   Graph_Iterative1047->GetXaxis()->SetLabelSize(0.05);
   Graph_Iterative1047->GetXaxis()->SetTitleSize(0.05);
   Graph_Iterative1047->GetXaxis()->SetTitleOffset(1.4);
   Graph_Iterative1047->GetXaxis()->SetTitleFont(42);
   Graph_Iterative1047->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_Iterative1047->GetYaxis()->SetLabelFont(42);
   Graph_Iterative1047->GetYaxis()->SetLabelSize(0.05);
   Graph_Iterative1047->GetYaxis()->SetTitleSize(0.05);
   Graph_Iterative1047->GetYaxis()->SetTitleOffset(1.4);
   Graph_Iterative1047->GetYaxis()->SetTitleFont(42);
   Graph_Iterative1047->GetZaxis()->SetLabelFont(42);
   Graph_Iterative1047->GetZaxis()->SetLabelSize(0.05);
   Graph_Iterative1047->GetZaxis()->SetTitleSize(0.05);
   Graph_Iterative1047->GetZaxis()->SetTitleOffset(1);
   Graph_Iterative1047->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Iterative1047);
   
   gre->Draw("p");
   
   Double_t g_poission_total_fx1048[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_total_fy1048[9] = { 4.962178, 4.512191, 3.857012, 3.145587, 2.567767, 2.085803, 1.696882, 1.400386, 1.199655 };
   Double_t g_poission_total_fex1048[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_total_fey1048[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_total_fx1048,g_poission_total_fy1048,g_poission_total_fex1048,g_poission_total_fey1048);
   gre->SetName("g_poission_total");
   gre->SetTitle("Graph");
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_total1048 = new TH1F("Graph_g_poission_total1048","Graph",100,0,82.25);
   Graph_g_poission_total1048->SetMinimum(0.9);
   Graph_g_poission_total1048->SetMaximum(6.1);
   Graph_g_poission_total1048->SetDirectory(nullptr);
   Graph_g_poission_total1048->SetStats(0);
   Graph_g_poission_total1048->SetLineWidth(2);
   Graph_g_poission_total1048->SetMarkerStyle(20);
   Graph_g_poission_total1048->SetMarkerSize(1.2);
   Graph_g_poission_total1048->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_total1048->GetXaxis()->SetRange(0,98);
   Graph_g_poission_total1048->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_total1048->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1048->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1048->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_total1048->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_total1048->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_total1048->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_total1048->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1048->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1048->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_total1048->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_total1048->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_total1048->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_total1048->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_total1048->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_total1048->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_total1048);
   
   gre->Draw("l");
   
   Double_t g_poission_v2_star_fx1049[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_v2_star_fy1049[9] = { 5.411536, 5.201725, 4.707584, 3.943134, 3.136646, 2.41212, 1.853958, 1.468896, 1.234053 };
   Double_t g_poission_v2_star_fex1049[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v2_star_fey1049[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_v2_star_fx1049,g_poission_v2_star_fy1049,g_poission_v2_star_fex1049,g_poission_v2_star_fey1049);
   gre->SetName("g_poission_v2_star");
   gre->SetTitle("Graph");
   gre->SetLineStyle(2);
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v2_star1049 = new TH1F("Graph_g_poission_v2_star1049","Graph",100,0,82.25);
   Graph_g_poission_v2_star1049->SetMinimum(0.9);
   Graph_g_poission_v2_star1049->SetMaximum(6.1);
   Graph_g_poission_v2_star1049->SetDirectory(nullptr);
   Graph_g_poission_v2_star1049->SetStats(0);
   Graph_g_poission_v2_star1049->SetLineWidth(2);
   Graph_g_poission_v2_star1049->SetMarkerStyle(20);
   Graph_g_poission_v2_star1049->SetMarkerSize(1.2);
   Graph_g_poission_v2_star1049->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_v2_star1049->GetXaxis()->SetRange(0,98);
   Graph_g_poission_v2_star1049->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1049->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1049->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1049->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_star1049->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v2_star1049->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_v2_star1049->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1049->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1049->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1049->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_star1049->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v2_star1049->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v2_star1049->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_star1049->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_star1049->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v2_star1049->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v2_star1049);
   
   gre->Draw("l");
   
   Double_t g_poission_v3_star_fx1050[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_v3_star_fy1050[9] = { 5.549673, 5.335771, 4.812453, 4.009034, 3.1759, 2.432295, 1.862233, 1.471324, 1.234846 };
   Double_t g_poission_v3_star_fex1050[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v3_star_fey1050[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_v3_star_fx1050,g_poission_v3_star_fy1050,g_poission_v3_star_fex1050,g_poission_v3_star_fey1050);
   gre->SetName("g_poission_v3_star");
   gre->SetTitle("Graph");
   gre->SetLineStyle(10);
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v3_star1050 = new TH1F("Graph_g_poission_v3_star1050","Graph",100,0,82.25);
   Graph_g_poission_v3_star1050->SetMinimum(0.9);
   Graph_g_poission_v3_star1050->SetMaximum(6.1);
   Graph_g_poission_v3_star1050->SetDirectory(nullptr);
   Graph_g_poission_v3_star1050->SetStats(0);
   Graph_g_poission_v3_star1050->SetLineWidth(2);
   Graph_g_poission_v3_star1050->SetMarkerStyle(20);
   Graph_g_poission_v3_star1050->SetMarkerSize(1.2);
   Graph_g_poission_v3_star1050->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_v3_star1050->GetXaxis()->SetRange(0,98);
   Graph_g_poission_v3_star1050->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1050->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1050->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1050->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_star1050->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v3_star1050->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_v3_star1050->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1050->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1050->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1050->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_star1050->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v3_star1050->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v3_star1050->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_star1050->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_star1050->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v3_star1050->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v3_star1050);
   
   gre->Draw("l");
   
   TLegend *leg = new TLegend(0.18,0.18,0.4,0.33,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   TLegendEntry *entry=leg->AddEntry("g_area_basic"," ","P");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#ff0000");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(20);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("Area"," Area Method","P");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#ff0000");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(24);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_mult_basic"," ","P");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#3366ff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("Multiplicity"," Multiplicity Method","P");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#3366ff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(25);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_sub1_basic"," ","P");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#009900");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(22);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("Iterative"," Iterative Method","P");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#009900");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(26);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   leg->Draw();
   
   leg = new TLegend(0.18,0.34,0.4,0.5,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   entry=leg->AddEntry("g_poission_total","#sigma_{P}","l");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(3);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_poission_v2_star","#sigma_{P}#kern[0.05]{#oplus}#kern[0.05]{#sigma_{NS}(v_{2})}","l");
   entry->SetLineColor(1);
   entry->SetLineStyle(2);
   entry->SetLineWidth(3);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_poission_v3_star","#sigma_{P}#kern[0.05]{#oplus}#kern[0.05]{#sigma_{NS}(v_{2} + v_{3})}","l");
   entry->SetLineColor(1);
   entry->SetLineStyle(10);
   entry->SetLineWidth(3);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   leg->Draw();
   TLatex *   tex = new TLatex(0.45,0.88,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.82,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.72,"#it{Open Points: Randomized#kern[0.05]{#eta#phi}}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetTextSize(0.035);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.76,"#it{Closed Points: Basic Cones}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetTextSize(0.035);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
