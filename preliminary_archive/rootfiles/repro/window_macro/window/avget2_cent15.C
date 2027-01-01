#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent15()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-201499.2,225.6143,1141836);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et2_cent15_fx1136[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent15_fy1136[8] = { 316.5388, 2841.565, 37939.7, 185322.1, 503725.6, 976971.7, 1515012, 890109.9 };
   Double_t g_avg_et2_cent15_fex1136[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent15_fey1136[8] = { 0.4634213, 4.930288, 71.83426, 366.4833, 1019.061, 2010.125, 3148.143, 1868.594 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent15_fx1136,g_avg_et2_cent15_fy1136,g_avg_et2_cent15_fex1136,g_avg_et2_cent15_fey1136);
   gre->SetName("g_avg_et2_cent15");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent151136 = new TH1F("Graph_g_avg_et2_cent151136","Graph",100,0,185.8);
   Graph_g_avg_et2_cent151136->SetMinimum(1);
   Graph_g_avg_et2_cent151136->SetMaximum(1074669);
   Graph_g_avg_et2_cent151136->SetDirectory(nullptr);
   Graph_g_avg_et2_cent151136->SetStats(0);
   Graph_g_avg_et2_cent151136->SetLineWidth(2);
   Graph_g_avg_et2_cent151136->SetMarkerStyle(20);
   Graph_g_avg_et2_cent151136->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent151136->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent151136->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent151136->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent151136->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent151136->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent151136->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent151136->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent151136->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent151136->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent151136->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent151136->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent151136->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent151136->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent151136->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent151136->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent151136->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent151136->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent151136->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent151136->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent151136);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"30-32%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
