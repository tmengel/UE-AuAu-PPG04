#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent4()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-28.19154,227.8704,159.7521);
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
   
   Double_t g_avg_et_cent4_fx1045[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent4_fy1045[8] = { 0.7034755, 2.782348, 8.297375, 20.6403, 38.39151, 61.55575, 90.27646, 115.6576 };
   Double_t g_avg_et_cent4_fex1045[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent4_fey1045[8] = { 0.0004680293, 0.001864656, 0.00559984, 0.01405023, 0.02638176, 0.04271621, 0.06308921, 0.08140213 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent4_fx1045,g_avg_et_cent4_fy1045,g_avg_et_cent4_fex1045,g_avg_et_cent4_fey1045);
   gre->SetName("g_avg_et_cent4");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent41045 = new TH1F("Graph_g_avg_et_cent41045","Graph",100,0,185.8);
   Graph_g_avg_et_cent41045->SetMinimum(0);
   Graph_g_avg_et_cent41045->SetMaximum(150.3549);
   Graph_g_avg_et_cent41045->SetDirectory(nullptr);
   Graph_g_avg_et_cent41045->SetStats(0);
   Graph_g_avg_et_cent41045->SetLineWidth(2);
   Graph_g_avg_et_cent41045->SetMarkerStyle(20);
   Graph_g_avg_et_cent41045->SetMarkerSize(1.2);
   Graph_g_avg_et_cent41045->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent41045->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent41045->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent41045->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent41045->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent41045->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent41045->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent41045->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent41045->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent41045->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent41045->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent41045->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent41045->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent41045->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent41045->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent41045->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent41045->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent41045->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent41045->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent41045->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent41045);
   
   gre->Draw("ap");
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
      tex = new TLatex(0.19,0.75,"8-10%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
